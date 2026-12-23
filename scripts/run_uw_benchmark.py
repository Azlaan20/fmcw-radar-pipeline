"""Score detectors and trackers on measured recordings (starts from the files of uw_extract.py).

    python scripts/run_uw_benchmark.py --split development --out results/uw_development.json
    python scripts/run_uw_benchmark.py --split heldout --out results/uw_heldout.json

Definitions, thresholds and the split are fixed in configs/uw_benchmark.json and docs/PROTOCOL_UW.md.
Third protocol: add --config configs/uw_benchmark_v3.json, see docs/PROTOCOL_V3.md.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from radarpipe import PipelineConfig
from radarpipe.cfar import ca_alpha, os_alpha, training_cells
from radarpipe.datasets import uw_radar_config
from radarpipe.datasets.uw import CLASSES, FRAME_PERIOD
from radarpipe.evaluation import (
    bootstrap_interval,
    label_velocities,
    match,
    rates,
    summarise_tracks,
    track_metrics,
    wrap,
)
from radarpipe.metrics import ospa
from radarpipe.tracking import MultiTargetTracker, cluster_points

ROOT = Path(__file__).resolve().parents[1]
N_TRAIN = training_cells()
RANK = round(0.75 * N_TRAIN)
SPAN = 2 * uw_radar_config().max_velocity
AZ_COLUMNS = {"calibrated_tdm": 8, "calibrated_only": 9, "tdm_only": 10, "neither": 11}


def pipeline_config(det: dict, trk: dict | None = None) -> PipelineConfig:
    trk = trk or {}
    return PipelineConfig(
        cfar_kind=det["kind"],
        pfa=det["pfa"],
        cfar_looks=det["looks"],
        dbscan_eps=det["dbscan_eps"],
        velocity_ambiguity=SPAN,
        **trk,
    )


def threshold(det: dict) -> float:
    return (
        ca_alpha(N_TRAIN, det["pfa"], det["looks"])
        if det["kind"] == "ca"
        else os_alpha(N_TRAIN, RANK, det["pfa"], det["looks"])
    )


class Recording:
    def __init__(self, folder: Path, name: str, conf: dict):
        z = np.load(folder / f"{name}.npz")
        self.name, self.conf, self.frames = name, conf, z["frames"]
        lab = z["labels"]
        self.all_labels = {int(k): lab[lab[:, 0] == k][:, 1:] for k in self.frames}
        self.velocity = label_velocities(self.all_labels, FRAME_PERIOD)
        self.labels = {k: rows[self.inside(rows[:, 2:4])] for k, rows in self.all_labels.items()}
        order = np.argsort(z["peaks"][:, 0], kind="stable")
        self.peaks = z["peaks"][order].astype(float)
        self.start = np.searchsorted(self.peaks[:, 0], self.frames)
        self.stop = np.searchsorted(self.peaks[:, 0], self.frames, side="right")

    def inside(self, xy: np.ndarray) -> np.ndarray:
        g, r = self.conf["region"], np.hypot(xy[:, 0], xy[:, 1])
        return (
            (np.abs(np.degrees(np.arctan2(xy[:, 0], xy[:, 1]))) <= g["max_abs_azimuth_deg"])
            & (r >= g["min_range_m"])
            & (r <= g["max_range_m"])
        )

    def moving(self, k: int) -> np.ndarray:
        lim = self.conf["moving_speed_mps"]
        return np.array([np.hypot(*self.velocity.get((k, int(u)), (0, 0))) > lim for u in self.labels[k][:, 0]], bool)

    def clusters(self, det: dict, az: str = "calibrated_tdm", noise: float = 0.0, seed: int = 0) -> list[list]:
        """Clusters per frame. ``noise`` adds synthetic Gaussian errors [m] to every measured point."""
        cfg, alpha = pipeline_config(det), threshold(det)
        rng, col, out = np.random.default_rng(seed), 3 if det["kind"] == "ca" else 4, []
        vmin = 0.13  # two Doppler bins: leakage of the Hann window after MTI
        for a, b in zip(self.start, self.stop):
            p = self.peaks[a:b]
            p = p[(p[:, col] > alpha) & (np.abs(p[:, 7]) > vmin)]
            xy = p[:, 6:7] * np.column_stack([np.sin(p[:, AZ_COLUMNS[az]]), np.cos(p[:, AZ_COLUMNS[az]])])
            if noise:
                xy = xy + rng.normal(0, noise, xy.shape)
            keep = self.inside(xy)
            out.append(cluster_points(np.column_stack([xy, p[:, 7]])[keep], cfg))
        return out


def positions(clusters: list) -> np.ndarray:
    return np.array([[c.x, c.y] for c in clusters]).reshape(-1, 2)


def score_detector(rec: Recording, det: dict, az: str = "calibrated_tdm") -> dict:
    """Counts and matched errors of one detector on one recording."""
    gate, cl = rec.conf["gate_m"], rec.clusters(det, az)
    c = {"tp": 0, "fn": 0, "unmatched": 0, "frames": len(rec.frames)}
    tight = {"1.0": 0, "3.0": 0}
    err, strata = [], defaultdict(lambda: [0, 0])
    for k, clusters in zip(rec.frames, cl):
        lab, mov, est = rec.labels[k], rec.moving(k), positions(clusters)
        pairs = dict(match(lab[:, 2:4], est, gate))
        c["unmatched"] += len(est) - len(pairs)
        for g in tight:
            tight[g] += sum(bool(mov[i]) for i, _ in match(lab[:, 2:4], est, float(g)))
        rng_all = np.hypot(lab[:, 2], lab[:, 3])
        for i, row in enumerate(lab):
            hit, v = i in pairs, rec.velocity.get((k, int(row[0])))
            if v is not None:
                sp, vr = float(np.hypot(*v)), float(v @ row[2:4] / rng_all[i])
                strata[
                    "speed "
                    + ("< 0.25" if sp < 0.25 else "0.25-0.5" if sp < 0.5 else "0.5-1.5" if sp < 1.5 else "> 1.5")
                ][hit] += 1
            if not mov[i]:
                continue
            c["tp" if hit else "fn"] += 1
            near = np.sum(np.abs(rng_all - rng_all[i]) < 1.5) > 1
            strata["class " + CLASSES.get(int(row[1]), "other")][hit] += 1
            strata["range " + ("< 8 m" if rng_all[i] < 8 else "8-16 m" if rng_all[i] < 16 else "> 16 m")][hit] += 1
            strata["other object within 1.5 m in range: " + ("yes" if near else "no")][hit] += 1
            strata["radial speed " + ("< 0.3" if abs(vr) < 0.3 else "0.3-1" if abs(vr) < 1 else "> 1")][hit] += 1
            if hit:
                q = clusters[pairs[i]]
                r, a = np.hypot(q.x, q.y), np.degrees(np.arctan2(q.x, q.y))
                err.append([r - rng_all[i], a - np.degrees(np.arctan2(row[2], row[3])), float(wrap(q.vr - vr, SPAN))])
    return {"counts": c, "tight": tight, "errors": err, "strata": dict(strata)}


def score_tracker(
    rec: Recording, clusters: list[list], trk: dict, drop: set[int] | None = None, jitter: float = 0.0, seed: int = 0
) -> dict:
    """Replay clusters through the tracker. Dropped frames are not delivered at all; the tracker sees a longer step."""
    rng = np.random.default_rng(seed)
    tracker = MultiTargetTracker(
        pipeline_config(rec.conf["detectors"][rec.conf["primary_detector"]], trk), FRAME_PERIOD
    )
    refs, tracks, ignore, dist, last_t = [], [], [], [], None
    current: list = []
    for n, (k, cl) in enumerate(zip(rec.frames, clusters)):
        t = k * FRAME_PERIOD
        if drop and n in drop:
            # nothing arrives: extrapolate the confirmed tracks for scoring only
            dt = t - last_t if last_t is not None else 0.0
            est = {x.tid: x.x[:2] + dt * x.x[2:] for x in current}
        else:
            t_meas = t + (rng.normal(0, jitter) if jitter else 0.0)
            dt = FRAME_PERIOD if last_t is None else max(t_meas - last_t, 1e-3)
            current = tracker.step(cl, dt)
            last_t = t_meas
            est = {x.tid: x.x[:2].copy() for x in current}
        est = {i: p for i, p in est.items() if rec.inside(p[None])[0]}
        lab, mov = rec.labels[k], rec.moving(k)
        refs.append({int(r[0]): r[2:4] for r in lab})
        ignore.append({int(r[0]) for r, m in zip(lab, mov) if not m})
        tracks.append(est)
        dist.append(
            ospa(lab[mov, 2:4], np.array(list(est.values())).reshape(-1, 2), c=5.0) if mov.any() or est else 0.0
        )
    out = track_metrics(refs, tracks, rec.conf["gate_m"], ignore)
    out["ospa_sum"] = float(np.sum(dist))
    return out


def nearest(points: np.ndarray, q: np.ndarray) -> float:
    return float(np.min(np.linalg.norm(points - q, axis=1)))


def static_objects(folder: Path, name: str, conf: dict) -> dict | None:
    """Labelled objects slower than 0.25 m/s, looked up in the zero-Doppler points of a run without MTI.

    Static points are everywhere (walls, poles), so a hit alone proves little. The same count with every label
    turned to a random azimuth at its own range gives the chance level.
    """
    if not (folder / f"{name}_static.npz").exists():
        return None
    full, rec = Recording(folder, name, conf), Recording(folder, f"{name}_static", conf)
    rng, det = np.random.default_rng(0), conf["detectors"][conf["primary_detector"]]
    lim, out = (
        np.radians(conf["region"]["max_abs_azimuth_deg"]),
        {"n": 0, "hit": 0, "chance_hit": 0.0, "static_points": 0, "frames": len(rec.frames)},
    )
    for k, a, b in zip(rec.frames, rec.start, rec.stop):
        p = rec.peaks[a:b]
        p = p[(p[:, 3 if det["kind"] == "ca" else 4] > threshold(det)) & (np.abs(p[:, 7]) <= 0.13)]
        xy = p[:, 6:7] * np.column_stack([np.sin(p[:, 8]), np.cos(p[:, 8])])
        out["static_points"] += len(xy)
        for row in rec.labels[k]:
            v = full.velocity.get((k, int(row[0])))
            if v is None or np.hypot(*v) >= 0.25 or not len(xy):
                continue
            r = np.hypot(row[2], row[3])
            az = rng.uniform(-lim, lim, 50)
            turned = r * np.column_stack([np.sin(az), np.cos(az)])
            out["n"] += 1
            out["hit"] += bool(nearest(xy, row[2:4]) <= 1.0)
            out["chance_hit"] += float(np.mean([nearest(xy, q) <= 1.0 for q in turned]))
    return out


def bursts(n: int, length: int, period: int = 150) -> set[int]:
    """Indices of dropped frames: one gap of ``length`` frames every ``period`` frames."""
    return {i for i in range(n) if i >= period and i % period < length}


def blank(clusters: list[list], where: set[int]) -> list[list]:
    """Frames arrive, but without any detection, so the tracker counts misses."""
    return [[] if i in where else c for i, c in enumerate(clusters)]


def evaluate(args: tuple) -> tuple[str, dict]:
    folder, name, conf = args
    rec, out = Recording(folder, name, conf), {}
    det_all, prim = conf["detectors"], conf["detectors"][conf["primary_detector"]]
    out["detectors"] = {d: score_detector(rec, det_all[d]) for d in det_all}
    out["angle"] = {a: score_detector(rec, prim, a)["errors"] for a in AZ_COLUMNS}
    cl, trackers = rec.clusters(prim), conf["trackers"]
    out["trackers"] = {t: score_tracker(rec, cl, trackers[t]) for t in trackers}
    orig = conf["detectors"]["ca_original"]
    out["trackers"]["ca_original + original tracker"] = score_tracker(
        rec, rec.clusters(orig), trackers["doppler_ekf_original"]
    )
    for label, (d, t) in conf.get("pairs", {}).items():
        out["trackers"][label] = score_tracker(rec, rec.clusters(det_all[d]), trackers[t])
    best, n = trackers[conf["primary_tracker"]], len(rec.frames)
    out["fault_injection"] = {
        "none": out["trackers"][conf["primary_tracker"]],
        "no frames for 0.33 s every 5 s": score_tracker(rec, cl, best, bursts(n, 10)),
        "no frames for 1.0 s every 5 s": score_tracker(rec, cl, best, bursts(n, 30)),
        "no detections in 10 frames every 5 s": score_tracker(rec, blank(cl, bursts(n, 10)), best),
        "no detections in 30 frames every 5 s": score_tracker(rec, blank(cl, bursts(n, 30)), best),
        "no detections in 30 frames, long coasting": score_tracker(
            rec, blank(cl, bursts(n, 30)), trackers["doppler_ekf_tuned_long_coasting"]
        ),
        "time stamp noise 5 ms": score_tracker(rec, cl, best, jitter=0.005),
        "time stamp noise 15 ms": score_tracker(rec, cl, best, jitter=0.015),
        "position noise 0.25 m per point": score_tracker(rec, rec.clusters(prim, noise=0.25), best),
        "position noise 0.50 m per point": score_tracker(rec, rec.clusters(prim, noise=0.50), best),
    }
    out["n"] = {
        "frames": n,
        "labelled_objects": sum(len(v) for v in rec.labels.values()),
        "moving_objects": int(sum(rec.moving(k).sum() for k in rec.frames)),
    }
    out["static"] = static_objects(folder, name, conf)
    return name, out


def rounded(x, n=3):
    if isinstance(x, dict):
        return {k: rounded(v, n) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rounded(v, n) for v in x]
    return round(float(x), n) if isinstance(x, (float, np.floating)) else x


def error_summary(e: list) -> dict:
    a = np.array(e).reshape(-1, 3)
    if not len(a):
        return {"pairs": 0}
    names = ("range_m", "azimuth_deg", "radial_velocity_mps_vs_label_difference")
    return {"pairs": len(a)} | {
        n: {
            "bias": float(a[:, i].mean()),
            "rmse": float(np.sqrt(np.mean(a[:, i] ** 2))),
            "median_abs": float(np.median(np.abs(a[:, i]))),
        }
        for i, n in enumerate(names)
    }


def pool_counts(parts: list[dict]) -> dict:
    return {k: sum(p["counts"][k] for p in parts) for k in parts[0]["counts"]}


def track_summary(parts: list[dict]) -> dict:
    s = summarise_tracks(parts)
    s["mota_95_interval_over_recordings"] = bootstrap_interval(parts, lambda p: summarise_tracks(p)["mota"])
    return s | {"mean_ospa_m": sum(p["ospa_sum"] for p in parts) / sum(p["frames"] for p in parts)}


def report(res: dict[str, dict], conf: dict) -> dict:
    names = list(res)
    out: dict = {"recordings": {n: res[n]["n"] for n in names}, "detectors": {}, "azimuth_variants": {}, "trackers": {}}
    for d in conf["detectors"]:
        parts = [res[n]["detectors"][d] for n in names]
        c = pool_counts(parts)
        lo, hi = bootstrap_interval(parts, lambda p: rates(pool_counts(p))["recall"])
        strata: dict = defaultdict(lambda: [0, 0])
        for p in parts:
            for k, (miss, hit) in p["strata"].items():
                strata[k][0] += miss
                strata[k][1] += hit
        out["detectors"][d] = rates(c) | {
            "recall_95_interval_over_recordings": [lo, hi],
            "counts": c,
            "threshold_factor": threshold(conf["detectors"][d]),
            "recall_at_gate_m": {
                g: sum(p["tight"][g] for p in parts) / max(c["tp"] + c["fn"], 1) for g in ("1.0", "3.0")
            },
            "recall_by_group": {k: {"recall": h / (m + h), "n": m + h} for k, (m, h) in sorted(strata.items())},
            "matched_errors": error_summary([e for p in parts for e in p["errors"]]),
            "recall_per_recording": {n: rates(p["counts"])["recall"] for n, p in zip(names, parts)},
        }
    for a in AZ_COLUMNS:
        s = error_summary([e for n in names for e in res[n]["angle"][a]])
        out["azimuth_variants"][a] = {"pairs": s["pairs"], **s.get("azimuth_deg", {})}
    out["trackers"] = {t: track_summary([res[n]["trackers"][t] for n in names]) for t in res[names[0]]["trackers"]}
    out["tracker_mota_per_recording"] = {
        t: {
            n: summarise_tracks([res[n]["trackers"][t]])["mota"]
            for n in names
            if res[n]["trackers"][t]["object_frames"]
        }
        for t in res[names[0]]["trackers"]
    }
    out["synthetic_faults_on_measured_input"] = {
        t: track_summary([res[n]["fault_injection"][t] for n in names]) for t in res[names[0]]["fault_injection"]
    }
    st = [res[n]["static"] for n in names if res[n]["static"]]
    if st:
        t = {k: sum(p[k] for p in st) for k in st[0]}
        out["static_objects_without_mti"] = {
            "object_frames": t["n"],
            "static_points_per_frame": t["static_points"] / t["frames"],
            "point_within_1m": t["hit"] / max(t["n"], 1),
            "by_chance": t["chance_hit"] / max(t["n"], 1),
        }
    return rounded(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--peaks", type=Path, default=ROOT / "data" / "uw_peaks")
    ap.add_argument("--config", type=Path, default=ROOT / "configs" / "uw_benchmark.json")
    ap.add_argument("--split", choices=["development", "heldout"], required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args()
    conf = json.loads(args.config.read_text())
    with ProcessPoolExecutor(args.workers) as pool:
        res = dict(pool.map(evaluate, [(args.peaks, n, conf) for n in conf["splits"][args.split]]))
    out = {"split": args.split, "gate_m": conf["gate_m"], **report(res, conf)}
    text = json.dumps(out, indent=2)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text + "\n", encoding="utf-8", newline="\n")
    print(text)


if __name__ == "__main__":
    main()
