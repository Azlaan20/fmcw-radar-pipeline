"""Three questions about the version 0.3 options, answered with recorded instead of simulated frames.

    python scripts/uw_v4_checks.py cfar      --data-dir data/uw    # does the fast OS-CFAR decide like the full map?
    python scripts/uw_v4_checks.py standing  --data-dir data/uw    # does the slow background keep standing people?
    python scripts/uw_v4_checks.py timing    --data-dir data/uw    # computing time, run this on an idle computer

Only development recordings are used. These are analyses without limits, not a held-out test.
"""

from __future__ import annotations

import argparse
import json
import platform
import time
import tracemalloc
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
from run_uw_benchmark import ROOT, pipeline_config

from radarpipe import RadarPipeline
from radarpipe.cfar import local_peaks, os_cfar, os_cfar_at
from radarpipe.datasets import UWRecording, uw_radar_config
from radarpipe.datasets.uw import FRAME_PERIOD
from radarpipe.evaluation import label_velocities, match
from radarpipe.processing import range_doppler

CONF = json.loads((ROOT / "configs" / "uw_benchmark_v3.json").read_text())
CFG = uw_radar_config()
PHASES = np.radians(CONF["channel_phases_deg"])
DET = CONF["detectors"][CONF["primary_detector"]]
BASE = replace(
    pipeline_config(DET, CONF["trackers"][CONF["primary_tracker"]]), single_precision=True, moving_threshold=0.13
)
SETTINGS = {
    "mean of the frame": BASE,
    "slow background": replace(BASE, background_time=10.0, moving_threshold=None),
    "slow background, slow points dropped": replace(BASE, background_time=10.0, moving_threshold=0.05),
}


def inside(xy: np.ndarray) -> np.ndarray:
    g, r = CONF["region"], np.hypot(xy[:, 0], xy[:, 1])
    angle = np.abs(np.degrees(np.arctan2(xy[:, 0], xy[:, 1])))
    return (angle <= g["max_abs_azimuth_deg"]) & (r >= g["min_range_m"]) & (r <= g["max_range_m"])


def cfar(path: Path) -> dict:
    rec, different, found, frames = UWRecording(path), 0, 0, 0
    par = (BASE.cfar_guard, BASE.cfar_train, BASE.pfa, BASE.os_rank, BASE.cfar_looks)
    for k in rec.frames[::60]:
        power = 10 ** (range_doppler(CFG, rec.raw(k), True, True).power_db / 10)
        peaks = local_peaks(power, np.ones(power.shape, bool))
        full = peaks & os_cfar(power, *par)
        fast = np.zeros_like(full)
        cells = np.argwhere(peaks)
        fast[tuple(cells[os_cfar_at(power, cells, *par)].T)] = True
        different += int((full != fast).sum())
        found += int(full.sum())
        frames += 1
    return {"frames": frames, "detections": found, "different_cells": different}


def standing(path: Path) -> dict:
    """Share of labelled objects with a track within the gate, by speed, for each way to remove the background."""
    rec = UWRecording(path)
    frames = rec.frames[:900]
    speed = label_velocities({k: rec.labels(k) for k in frames}, FRAME_PERIOD)
    pipes = {n: RadarPipeline(CFG, p, FRAME_PERIOD, channel_phases=PHASES) for n, p in SETTINGS.items()}
    count = {n: {"slow": [0, 0], "moving": [0, 0], "unmatched": 0} for n in pipes}
    first, shift, last = None, [], None
    for k in frames:
        raw = rec.raw(k)
        still = raw.mean(axis=1)  # what stands still, per channel and sample
        if first is not None:  # phase between this frame and the first one, and how alike they are
            c = np.vdot(first, still)
            shift.append((np.angle(c), abs(c) / np.linalg.norm(first) / np.linalg.norm(still)))
        else:
            first = still
        dt = FRAME_PERIOD if last is None else (k - last) * FRAME_PERIOD
        last = k
        lab = rec.labels(k)
        lab = lab[inside(lab[:, 2:4])]
        for n, pipe in pipes.items():
            xy = np.array([t.x[:2] for t in pipe.process(raw, dt).tracks]).reshape(-1, 2)
            xy = xy[inside(xy)]
            pairs = dict(match(lab[:, 2:4], xy, CONF["gate_m"]))
            count[n]["unmatched"] += len(xy) - len(pairs)
            for i, row in enumerate(lab):
                v = speed.get((k, int(row[0])))
                if v is None or 0.25 <= np.hypot(*v) <= 0.5:
                    continue
                c = count[n]["slow" if np.hypot(*v) < 0.25 else "moving"]
                c[0] += i in pairs
                c[1] += 1
    angle, alike = np.array(shift).T
    return {
        "frames": len(frames),
        "settings": count,
        "phase_change_between_frames_deg": round(float(np.degrees(np.std(np.diff(np.unwrap(angle))))), 2),
        "likeness_to_the_first_frame_median": round(float(np.median(alike)), 4),
    }


def timing(paths: list[Path], per_recording: int = 200) -> dict:
    from threadpoolctl import threadpool_limits

    out = {}
    with threadpool_limits(1):
        for n in ("mean of the frame", "slow background"):
            ms, peak = [], 0
            for path in paths:
                rec = UWRecording(path)
                pipe = RadarPipeline(CFG, SETTINGS[n], FRAME_PERIOD, channel_phases=PHASES)
                for j, k in enumerate(rec.frames[: per_recording + 5]):
                    raw = rec.raw(k)
                    a = time.perf_counter()
                    pipe.process(raw)
                    if j >= 5:  # the first frames fill caches
                        ms.append(1000 * (time.perf_counter() - a))
                tracemalloc.start()
                pipe.process(raw)
                peak = max(peak, tracemalloc.get_traced_memory()[1])
                tracemalloc.stop()
            q = np.percentile(ms, [50, 95, 99])
            out[n] = {
                "frames": len(ms),
                "mean_ms": round(float(np.mean(ms)), 1),
                "p50_ms": round(float(q[0]), 1),
                "p95_ms": round(float(q[1]), 1),
                "p99_ms": round(float(q[2]), 1),
                "max_ms": round(float(np.max(ms)), 1),
                "share_over_33ms": round(float(np.mean(np.array(ms) > 1000 * FRAME_PERIOD)), 4),
                "peak_memory_mb": round(peak / 1e6, 1),
            }
    out["system"] = {
        "processor": platform.processor(),
        "system": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "threads": 1,
        "note": "from the recorded raw cube to the tracks, reading the file is not included",
    }
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("part", choices=["cfar", "standing", "timing"])
    ap.add_argument("--data-dir", type=Path, default=ROOT / "data" / "uw")
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "uw_v4_checks.json")
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    paths = [a.data_dir / f"{n}.zip" for n in CONF["splits"]["development"]]
    if a.part == "timing":
        result: dict = timing(paths[::3])
    else:
        with ProcessPoolExecutor(a.workers) as pool:
            result = dict(zip([p.stem for p in paths], pool.map({"cfar": cfar, "standing": standing}[a.part], paths)))
    data = json.loads(a.out.read_text()) if a.out.exists() else {}
    data[a.part] = result
    a.out.write_text(json.dumps(data, indent=1) + "\n", newline="\n")
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
