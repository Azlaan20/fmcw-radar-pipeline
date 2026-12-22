"""Channel phases and a label-free test of the TDM Doppler correction.

    python scripts/uw_calibration.py --split development --out results/uw_calibration_development.json

Snapshots: the strongest moving cell near each labelled object (every 4th frame, more than 28 dB above the median cell).
The channel phases come from the development split only. The azimuth reference of the test uses the two
transmitter groups separately and adds their spectra without phase, so no Doppler phase can enter it.
"""

from __future__ import annotations

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

from radarpipe.calibration import apply_calibration, estimate_channel_phases
from radarpipe.datasets import UWRecording, uw_radar_config
from radarpipe.datasets.uw import FRAME_PERIOD
from radarpipe.evaluation import label_velocities
from radarpipe.processing import estimate_azimuth, range_doppler

ROOT = Path(__file__).resolve().parents[1]


def snapshots(path: Path) -> tuple[str, np.ndarray, np.ndarray]:
    """Returns (velocity, label azimuth) and the raw complex snapshots."""
    cfg, rec = uw_radar_config(), UWRecording(path)
    labels = {k: rec.labels(k) for k in rec.frames}
    vel, info, snap = label_velocities(labels, FRAME_PERIOD), [], []
    for k in rec.frames[::4]:
        use = [r for r in labels[k] if (k, int(r[0])) in vel]
        if not use:
            continue
        cube = range_doppler(cfg, rec.raw(k))
        power = 10 ** (cube.power_db / 10)
        power[:, (cfg.range_axis < 1) | (cfg.range_axis > 27)] = 0
        power[np.abs(cfg.velocity_axis) < 0.2] = 0
        floor = np.median(power[power > 0])
        for r in use:
            dist = np.hypot(r[2], r[3])
            local = np.where(np.abs(cfg.range_axis - dist) < 2.0, power, 0)
            d, b = np.unravel_index(local.argmax(), local.shape)
            vr = vel[k, int(r[0])] @ r[2:4] / dist
            if local[d, b] > 10**2.8 * floor and abs(cfg.velocity_axis[d] - vr) < 1.5:
                info.append([cfg.velocity_axis[d], np.arctan2(r[2], r[3])])
                snap.append(cube.data[:, d, b])
    return rec.name, np.array(info).reshape(-1, 2), np.array(snap).reshape(-1, cfg.n_virtual)


def tdm_free_azimuth(cfg, s: np.ndarray) -> np.ndarray:
    u = np.linspace(-1, 1, 2001)
    steer = np.exp(-1j * np.pi * np.outer(np.arange(cfg.n_rx), u))
    return np.arcsin(u[sum(np.abs(g @ steer) ** 2 for g in np.split(s, cfg.n_tx, axis=1)).argmax(axis=1)])


def angle_test(cfg, info: np.ndarray, s: np.ndarray, phases: np.ndarray) -> dict:
    s = apply_calibration(s.T, phases).T
    v, ref, out = info[:, 0], tdm_free_azimuth(cfg, s), {"targets": len(s)}
    for name, vel in (("without_tdm_correction", [None] * len(s)), ("with_tdm_correction", v)):
        e = np.array([estimate_azimuth(cfg, a, b) for a, b in zip(s, vel)]) - ref
        ok = np.abs(e) < 0.2  # leaves out ambiguous peaks of the two-target case
        slope = np.polyfit(v[ok], e[ok], 1)[0]
        out[name] = {
            "used": int(ok.sum()),
            "slope_deg_per_mps": round(float(np.degrees(slope)), 2),
            "sd_deg": round(float(np.degrees(e[ok].std())), 2),
        }
    e = ref - info[:, 1]
    ok = np.abs(e) < 0.3
    out["tdm_free_minus_label_slope_deg_per_mps"] = round(float(np.degrees(np.polyfit(v[ok], e[ok], 1)[0])), 2)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", type=Path, default=ROOT / "data" / "uw")
    ap.add_argument("--split", choices=["development", "heldout"], required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    conf, cfg = json.loads((ROOT / "configs" / "uw_benchmark.json").read_text()), uw_radar_config()
    phases = np.radians(conf["channel_phases_deg"])
    with ProcessPoolExecutor(args.workers) as pool:
        data = [
            d
            for d in pool.map(snapshots, [args.data_dir / f"{n}.zip" for n in conf["splits"][args.split]])
            if len(d[1]) >= 40
        ]
    est = lambda info, s: [round(float(x), 1) for x in np.degrees(estimate_channel_phases(cfg, s, info[:, 0]))]
    out = {
        "split": args.split,
        "frozen_channel_phases_deg": conf["channel_phases_deg"],
        "phases_estimated_here_deg": {
            "all": est(np.vstack([d[1] for d in data]), np.vstack([d[2] for d in data])),
            **{n: est(i, s) for n, i, s in data},
        },
        "theory_tx_phase_step_deg_per_mps": round(float(np.degrees(4 * np.pi * cfg.chirp_period / cfg.wavelength)), 1),
        "azimuth_against_tdm_free_estimate": {n: angle_test(cfg, i, s, phases) for n, i, s in data},
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
