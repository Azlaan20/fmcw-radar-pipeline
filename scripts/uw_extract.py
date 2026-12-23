"""Turn raw ADC recordings into local range-Doppler peaks (one compressed file per recording).

    python scripts/uw_extract.py --data-dir data/uw --out data/uw_peaks --split development

Every later comparison of detectors and trackers starts from these peaks, so all variants see the same input.
Columns: frame, doppler bin, range bin, ratio to CA noise, ratio to OS noise, power [dB], range [m],
radial velocity [m/s], azimuth [rad] for: calibrated + TDM, calibrated only, TDM only, neither.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

from radarpipe.calibration import apply_calibration
from radarpipe.cfar import local_peaks, threshold_ratio
from radarpipe.datasets import UWRecording, uw_radar_config
from radarpipe.processing import estimate_azimuth, range_doppler

ROOT = Path(__file__).resolve().parents[1]
MIN_RATIO = 2.0  # below every threshold used later; keeps the files small


def extract(args) -> str:
    path, out, phases, remove_static, step = args
    cfg, rec = uw_radar_config(), UWRecording(path)
    rows, labels, read_ms, proc_ms = [], [], [], []
    for k in rec.frames[::step]:
        t0 = time.perf_counter()
        raw = rec.raw(k)
        t1 = time.perf_counter()
        cube = range_doppler(cfg, raw, remove_static=remove_static)
        power = 10 ** (cube.power_db / 10)
        mask = local_peaks(power, np.ones(power.shape, bool))
        mask[:, cfg.range_axis < 1.0] = False
        mask[:, int(0.95 * cfg.n_samples) :] = False
        cells = np.argwhere(mask)
        ca, os_ = threshold_ratio(power, cells, "ca"), threshold_ratio(power, cells, "os")
        keep = (ca > MIN_RATIO) | (os_ > MIN_RATIO)
        cal = apply_calibration(cube.data, phases)
        for (d, r), a, b in zip(cells[keep], ca[keep], os_[keep]):
            v = cfg.velocity_axis[d]
            rows.append(
                [
                    k,
                    d,
                    r,
                    a,
                    b,
                    cube.power_db[d, r],
                    cfg.range_axis[r],
                    v,
                    estimate_azimuth(cfg, cal[:, d, r], v),
                    estimate_azimuth(cfg, cal[:, d, r]),
                    estimate_azimuth(cfg, cube.data[:, d, r], v),
                    estimate_azimuth(cfg, cube.data[:, d, r]),
                ]
            )
        proc_ms.append(1e3 * (time.perf_counter() - t1))
        read_ms.append(1e3 * (t1 - t0))
        labels += [[k, *row] for row in rec.labels(k)]
    np.savez_compressed(
        out,
        peaks=np.array(rows, dtype=np.float32),
        labels=np.array(labels).reshape(-1, 7),
        frames=np.array(rec.frames[::step]),
        missing=np.array(rec.missing),
        read_ms=read_ms,
        proc_ms=proc_ms,
    )
    return f"{rec.name}: {len(proc_ms)} frames, {len(rows)} peaks, {np.median(proc_ms):.0f} ms per frame"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", type=Path, default=ROOT / "data" / "uw")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "uw_peaks")
    ap.add_argument("--config", type=Path, default=ROOT / "configs" / "uw_benchmark.json")
    ap.add_argument("--split", choices=["development", "heldout"], required=True)
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--step", type=int, default=1)
    ap.add_argument("--keep-static", action="store_true", help="skip the moving-target indication (MTI) step")
    args = ap.parse_args()
    conf = json.loads(args.config.read_text())
    args.out.mkdir(parents=True, exist_ok=True)
    tag = "_static" if args.keep_static else ""
    jobs = [
        (
            args.data_dir / f"{n}.zip",
            args.out / f"{n}{tag}.npz",
            np.radians(conf["channel_phases_deg"]),
            not args.keep_static,
            args.step,
        )
        for n in conf["splits"][args.split]
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        for msg in pool.map(extract, jobs):
            print(msg, flush=True)


if __name__ == "__main__":
    main()
