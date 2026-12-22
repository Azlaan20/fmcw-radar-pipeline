"""Slow and stopping objects in simulation, old against new chain, and the computing time of the whole chain.

    python scripts/run_synthetic_v2.py --split heldout --out results/synthetic_v2_heldout.json
    python scripts/run_synthetic_v2.py --timing --out results/timing_v2.json      (alone on the computer)

Cases and limits: configs/synthetic_v2.json and docs/PROTOCOL_V2.md. Radar settings are those of the UW recordings.
"""

from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import argparse
import json
import platform
import time
import tracemalloc
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from radarpipe import PipelineConfig, RadarPipeline, Target, synthesize_frame
from radarpipe.cfar import local_peaks, os_cfar, os_cfar_at
from radarpipe.datasets import uw_radar_config

ROOT = Path(__file__).resolve().parents[1]
CFG = uw_radar_config()
GATE = 1.0  # [m]


class _Silent:
    """Stands in for the random generator: walls without noise."""

    def uniform(self, *_):
        return 0.0

    def standard_normal(self, shape):
        return np.zeros(shape)


def walls(rng) -> np.ndarray:
    items = [Target(rng.uniform(-8, 8), rng.uniform(3, 24), rcs=float(rng.uniform(0.3, 5))) for _ in range(12)]
    return synthesize_frame(CFG, items, _Silent(), coherent=True)  # type: ignore[arg-type]


def person(rng, speed: float, rcs: float) -> Target:
    y = rng.uniform(6, 14)
    heading = rng.uniform(0, 2 * np.pi)
    x = rng.uniform(-0.4, 0.4) * y
    return Target(x, y, speed * np.sin(heading), speed * np.cos(heading), rcs=rcs, length=0.4, width=0.5)


def drive(job) -> tuple[str, dict]:
    case, speed, seed, conf = job
    c, dt = conf["cases"][case], conf["frame_period_s"]
    rng = np.random.default_rng([seed, zlib.crc32(f"{case}{speed}".encode())])
    background, target = walls(rng), person(rng, speed, c.get("rcs", 1.0))
    chains = {k: RadarPipeline(CFG, PipelineConfig(**v), dt) for k, v in conf["chains"].items()}
    count = {k: np.zeros(4) for k in chains}
    settle = round(conf["settle_s"] / dt)
    frames, phase = settle + round(5.0 / dt), 0.0
    for k in range(frames):
        if c.get("stop") and k == settle:
            target.vx = target.vy = 0.0
        phase += np.radians(c.get("phase_step_deg", 0.0)) * rng.standard_normal()
        echo = background + synthesize_frame(CFG, [target], _Silent(), coherent=True)  # type: ignore[arg-type]
        noise = synthesize_frame(CFG, [], rng)
        raw = echo * np.exp(1j * phase) + noise
        for name, chain in chains.items():
            r = chain.process(raw)
            if k < settle:
                continue
            near = [np.hypot(p.x - target.x, p.y - target.y) <= GATE for p in r.clusters]
            tracks = [np.hypot(t.x[0] - target.x, t.x[1] - target.y) <= GATE for t in r.tracks]
            count[name] += [any(near), any(tracks), sum(not n for n in tracks), 1]
        target = target.step(dt)
    return case, {"speed": speed, "seed": seed, "counts": {k: v.tolist() for k, v in count.items()}}


def benchmark(conf: dict, split: str, workers: int, cases: list[str] | None) -> dict:
    first, n = conf["seeds"][split]
    names = cases or list(conf["cases"])
    jobs = [(c, v, s, conf) for c in names for v in conf["cases"][c]["speeds"] for s in range(first, first + n)]
    rows: dict[str, list] = {c: [] for c in names}
    with ProcessPoolExecutor(workers) as ex:
        for case, row in ex.map(drive, jobs):
            rows[case].append(row)
    out: dict = {}
    for case, rs in rows.items():
        out[case] = {"runs": len(rs)}
        for chain in conf["chains"]:
            m = np.array([r["counts"][chain] for r in rs])
            share = m[:, 1] / m[:, 3]
            pick = np.random.default_rng(0).integers(0, len(share), (4000, len(share)))
            out[case][chain] = {
                "detected": float((m[:, 0] / m[:, 3]).mean()),
                "tracked": float(share.mean()),
                "tracked_interval95": [float(q) for q in np.percentile(share[pick].mean(axis=1), [2.5, 97.5])],
                "tracked_worst_run": float(share.min()),
                "other_tracks_per_frame": float(m[:, 2].sum() / m[:, 3].sum()),
            }
    return out


def same_detections(frames: int, seed: int) -> dict:
    """The fast detector against the full map, decision by decision."""
    rng = np.random.default_rng(seed)
    differ = total = 0
    for k in range(frames):
        p = rng.gamma(8, 1 / 8, (CFG.n_chirps, CFG.n_samples))
        for _ in range(20):
            p[rng.integers(CFG.n_chirps), rng.integers(CFG.n_samples)] *= 10 ** rng.uniform(0.3, 4)
        pfa = [1e-3, 1e-5, 1e-9][k % 3]
        slow = local_peaks(p, os_cfar(p, pfa=pfa, looks=8))
        cells = np.argwhere(local_peaks(p, np.ones(p.shape, bool)))
        fast = np.zeros(p.shape, bool)
        fast[tuple(cells[os_cfar_at(p, cells, pfa=pfa, looks=8)].T)] = True
        differ, total = differ + int((slow != fast).sum()), total + int(slow.sum())
    return {"frames": frames, "detections": total, "different_cells": differ}


def timing(conf: dict, frames: int) -> dict:
    """Computing time per frame of the whole chain, from the raw cube to the tracks, without reading files."""
    rng = np.random.default_rng(1)
    background = walls(rng)
    people = [person(rng, v, 1.0) for v in (0.1, 0.5, 1.0, 1.5)]
    raws = [background + synthesize_frame(CFG, people, rng, coherent=True) for _ in range(6)]
    out: dict = {}
    for name, v in conf["chains"].items():
        chain, ms = RadarPipeline(CFG, PipelineConfig(**v), conf["frame_period_s"]), []
        for k in range(frames + 10):
            t = time.perf_counter()
            chain.process(raws[k % len(raws)])
            ms.append(1e3 * (time.perf_counter() - t))
        ms = ms[10:]
        tracemalloc.start()
        chain.process(raws[0])
        peak = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        out[name] = {
            **{f"p{q}_ms": float(np.percentile(ms, q)) for q in (50, 95, 99)},
            "max_ms": max(ms),
            "over_33ms": float(np.mean(np.array(ms) > 1e3 / 30)),
            "peak_memory_mb": peak / 1e6,
        }
    power = 10 ** (chain.process(raws[0]).cube.power_db / 10)
    t = time.perf_counter()
    os_cfar(power, pfa=1e-9, looks=8)
    out["full_map_os_cfar_ms"] = 1e3 * (time.perf_counter() - t)
    out["frames"], out["shape"] = frames, [CFG.n_virtual, CFG.n_chirps, CFG.n_samples]
    out["system"] = {
        "processor": platform.processor(),
        "system": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "threads": 1,
    }
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--split", choices=["development", "heldout"], default="development")
    ap.add_argument("--cases", nargs="*")
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--frames", type=int, default=600)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    conf = json.loads((ROOT / "configs" / "synthetic_v2.json").read_text())
    if a.timing:
        res = timing(conf, a.frames)
    else:
        res = {"split": a.split, "cases": benchmark(conf, a.split, a.workers, a.cases)}
        res["same_detections"] = same_detections(60, conf["seeds"][a.split][0])
    text = json.dumps(res, indent=1)
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(text + "\n", newline="\n")
    print(text)


if __name__ == "__main__":
    main()
