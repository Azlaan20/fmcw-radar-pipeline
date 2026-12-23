"""Replay file for the demo: what the frozen chain produced on one held-out recording, frame by frame.

    python scripts/build_replay.py --peaks data/uw_peaks --out results/replay.json

The recording is the held-out one whose tracking score is closest to the score of all together, not the best one.
Nothing is drawn or smoothed by hand: clusters, tracks and labels are the values that were scored.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from run_uw_benchmark import ROOT, Recording, pipeline_config

from radarpipe.datasets.uw import FRAME_PERIOD
from radarpipe.evaluation import match
from radarpipe.tracking import MultiTargetTracker


def typical(result: dict) -> str:
    score = result["trackers"]["v3"]["mota"]
    per = {k: v for k, v in result["tracker_mota_per_recording"]["v3"].items() if v is not None}
    return min(per, key=lambda k: abs(per[k] - score))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--peaks", type=Path, default=ROOT / "data" / "uw_peaks")
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "replay.json")
    a = ap.parse_args()
    conf = json.loads((ROOT / "configs" / "uw_benchmark_v3.json").read_text())
    result = json.loads((ROOT / "results" / "uw_v3_heldout.json").read_text())
    name = typical(result)
    rec, det = Recording(a.peaks, name, conf), conf["detectors"][conf["primary_detector"]]
    tracker = MultiTargetTracker(pipeline_config(det, conf["trackers"][conf["primary_tracker"]]), FRAME_PERIOD)
    short: dict[int, int] = {}
    frames, last = [], None
    for k, clusters in zip(rec.frames, rec.clusters(det)):
        t = k * FRAME_PERIOD
        tracks = tracker.step(clusters, FRAME_PERIOD if last is None else t - last)
        last = t
        tracks = [x for x in tracks if rec.inside(x.x[None, :2])[0]]
        lab, moving = rec.labels[k], rec.moving(k)
        found = dict(match(lab[:, 2:4], np.array([x.x[:2] for x in tracks]), conf["gate_m"]))
        frames.append(
            {
                "t": round(float(t - rec.frames[0] * FRAME_PERIOD), 2),
                "clusters": [[round(c.x, 2), round(c.y, 2), round(c.vr, 1)] for c in clusters],
                "tracks": [[short.setdefault(x.tid, len(short) + 1), *np.round(x.x, 2).tolist()] for x in tracks],
                # number, x, y, moving, found by a track within the gate
                "labels": [
                    [int(r[0]), *np.round(r[2:4], 2).tolist(), int(m), int(i in found)]
                    for i, (r, m) in enumerate(zip(lab, moving))
                ],
            }
        )
    out = {
        "recording": name,
        "source": "UW recordings by X. Gao et al., doi:10.21227/xm40-jx59, CC BY 4.0",
        "mota": result["tracker_mota_per_recording"]["v3"][name],
        "mota_all": result["trackers"]["v3"]["mota"],
        "gate_m": conf["gate_m"],
        "frames": frames[::2],  # 15 of 30 frames per second are shown
    }
    a.out.write_text(json.dumps(out, separators=(",", ":")) + "\n", newline="\n")
    print(name, len(out["frames"]), "frames", a.out.stat().st_size // 1024, "kB")


if __name__ == "__main__":
    main()
