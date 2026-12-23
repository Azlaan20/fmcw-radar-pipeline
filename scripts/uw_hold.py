"""Does it help to hold the track of an object that stops? Measured recordings, starts from the files of uw_extract.py.

    python scripts/uw_hold.py --split development --out results/uw_hold_development.json
    python scripts/uw_hold.py --split heldout --hold 5 0.5 --out results/uw_hold_heldout.json

An object without Doppler shift disappears with the background. Labelled objects slower than 0.25 m/s are divided into
those that moved faster than 0.5 m/s earlier in the recording (stopped) and those that never did (always still).
"""

from __future__ import annotations

import argparse
import itertools
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from run_uw_benchmark import ROOT, Recording, pipeline_config

from radarpipe.datasets.uw import FRAME_PERIOD
from radarpipe.evaluation import match, track_metrics
from radarpipe.tracking import MultiTargetTracker

KINDS = ("moving", "stopped", "always still")


def replay(rec: Recording, clusters: list[list], hold: tuple[float, float] | None) -> dict:
    conf = rec.conf
    extra = {} if hold is None else {"hold_time": hold[0], "hold_speed": hold[1]}
    det, trk = conf["detectors"][conf["primary_detector"]], conf["trackers"][conf["primary_tracker"]]
    tracker = MultiTargetTracker(pipeline_config(det, trk | extra), FRAME_PERIOD)
    count = {k: [0, 0] for k in KINDS}
    unmatched, held_wrong, last, moved = 0, 0, None, set()
    refs, tracks, ignore = [], [], []
    for k, cl in zip(rec.frames, clusters):
        found = tracker.step(cl, FRAME_PERIOD if last is None else (k - last) * FRAME_PERIOD)
        last = k
        found = [t for t in found if rec.inside(t.x[None, :2])[0]]
        lab, mov = rec.labels[k], rec.moving(k)
        moved |= {int(u) for u, m in zip(lab[:, 0], mov) if m}
        pairs = dict(match(lab[:, 2:4], np.array([t.x[:2] for t in found]).reshape(-1, 2), conf["gate_m"]))
        free = set(range(len(found))) - set(pairs.values())
        unmatched += len(free)
        held_wrong += sum(found[j].held is not None for j in free)
        for i, row in enumerate(lab):
            v = rec.velocity.get((k, int(row[0])))
            if v is None:
                continue
            speed = np.hypot(*v)
            if 0.25 <= speed <= conf["moving_speed_mps"]:
                continue
            kind = "moving" if speed > 0.25 else "stopped" if int(row[0]) in moved else "always still"
            count[kind][0] += i in pairs
            count[kind][1] += 1
        refs.append({int(r[0]): r[2:4] for r in lab})
        ignore.append({int(r[0]) for r, m in zip(lab, mov) if not m})
        tracks.append({t.tid: t.x[:2].copy() for t in found})
    m = track_metrics(refs, tracks, conf["gate_m"], ignore)
    return {"count": count, "unmatched": unmatched, "held_wrong": held_wrong, "frames": len(rec.frames), "mot": m}


def one(args) -> tuple[str, dict]:
    folder, name, conf, holds = args
    rec = Recording(folder, name, conf)
    clusters = rec.clusters(conf["detectors"][conf["primary_detector"]])
    return name, {"off" if h is None else f"{h[0]:g} s, {h[1]:g} m/s": replay(rec, clusters, h) for h in holds}


def total(rows: list[dict]) -> dict:
    out: dict = {}
    for k in KINDS:
        hit, n = np.sum([r["count"][k] for r in rows], axis=0)
        out[f"recall {k}"] = round(float(hit / max(n, 1)), 4)
        out[f"objects {k}"] = int(n)
    frames = sum(r["frames"] for r in rows)
    out["unmatched_tracks_per_frame"] = round(sum(r["unmatched"] for r in rows) / frames, 4)
    out["of_these_held"] = round(sum(r["held_wrong"] for r in rows) / frames, 4)
    s = {k: sum(r["mot"][k] for r in rows) for k in ("object_frames", "hits", "unmatched", "id_switches")}
    errors = s["object_frames"] - s["hits"] + s["unmatched"] + s["id_switches"]
    out["mota_moving"] = round(1 - errors / max(s["object_frames"], 1), 4)
    out["id_switches"] = int(s["id_switches"])
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--peaks-dir", type=Path, default=ROOT / "data" / "uw_peaks")
    ap.add_argument("--split", choices=["development", "heldout"], required=True)
    ap.add_argument("--hold", type=float, nargs=2, metavar=("SECONDS", "SPEED"), help="one setting instead of all")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    conf = json.loads((ROOT / "configs" / "uw_benchmark_v3.json").read_text())
    holds = [tuple(a.hold)] if a.hold else list(itertools.product((2.0, 5.0, 10.0, 30.0), (0.3, 0.5, 0.8, 1.2)))
    jobs = [(a.peaks_dir, n, conf, [None, *holds]) for n in conf["splits"][a.split]]
    with ProcessPoolExecutor(a.workers) as pool:
        rows = dict(pool.map(one, jobs))
    result = {
        "split": a.split,
        "summary": {s: total([r[s] for r in rows.values()]) for s in next(iter(rows.values()))},
        "recordings": {n: {s: total([x]) for s, x in r.items()} for n, r in rows.items()},
    }
    a.out.write_text(json.dumps(result, indent=1) + "\n", newline="\n")
    for s, x in result["summary"].items():
        print(s, x)


if __name__ == "__main__":
    main()
