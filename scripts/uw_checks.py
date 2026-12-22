"""False-alarm rate on target-free Doppler cells, and processing time per frame, on development data.

python scripts/uw_checks.py --data-dir data/uw --out results/uw_checks.json
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import time
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import psutil
import scipy

from radarpipe import PipelineConfig, RadarPipeline
from radarpipe.cfar import ca_cfar, os_cfar
from radarpipe.datasets import UWRecording, uw_radar_config
from radarpipe.processing import range_doppler

ROOT = Path(__file__).resolve().parents[1]


def false_alarms(rec: UWRecording, frames: list[int]) -> dict:
    """The recording shows one parked car. Cells above 4 m/s are treated as noise only; the design value holds for
    independent exponential (1 look) or Gamma (8 looks) cells, which windowed and averaged real data are not."""
    cfg = uw_radar_config()
    v_ok, r_ok = np.abs(cfg.velocity_axis) > 4.0, (cfg.range_axis > 1) & (cfg.range_axis < 25)
    cases = [
        (k, p, n) for k in ("ca", "os") for p, n in ((1e-2, 1), (1e-3, 1), (1e-5, 1), (1e-2, 8), (1e-3, 8), (1e-5, 8))
    ]
    hits, cells = dict.fromkeys(cases, 0), 0
    for f in frames:
        power = 10 ** (range_doppler(cfg, rec.raw(f), remove_static=True).power_db / 10)
        for kind, pfa, looks in cases:
            m = (ca_cfar if kind == "ca" else os_cfar)(power, pfa=pfa, looks=looks)
            hits[kind, pfa, looks] += int(m[np.ix_(v_ok, r_ok)].sum())
        cells += int(v_ok.sum() * r_ok.sum())
    return {
        "cells": cells,
        "frames": len(frames),
        "cases": [
            {
                "cfar": k,
                "design_pfa": p,
                "looks_in_threshold": n,
                "measured_rate": hits[k, p, n] / cells,
                "exceedances": hits[k, p, n],
            }
            for k, p, n in cases
        ],
    }


def timing(rec: UWRecording, frames: list[int], kind: str, phases: np.ndarray) -> dict:
    cfg = uw_radar_config()
    pipe = RadarPipeline(cfg, PipelineConfig(cfar_kind=kind, dbscan_eps=1.5), 1 / 30, channel_phases=phases)
    raws, ms = [rec.raw(f) for f in frames], []
    for r in raws:
        t = time.perf_counter()
        pipe.process(r)
        ms.append(1e3 * (time.perf_counter() - t))
    return {
        "frames": len(ms),
        "median_ms": round(float(np.median(ms)), 1),
        "p95_ms": round(float(np.percentile(ms, 95)), 1),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", type=Path, default=ROOT / "data" / "uw")
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "uw_checks.json")
    args = ap.parse_args()
    phases = np.radians(json.loads((ROOT / "configs" / "uw_benchmark.json").read_text())["channel_phases_deg"])
    quiet, busy = (
        UWRecording(args.data_dir / "2019_04_09_css1000.zip"),
        UWRecording(args.data_dir / "2019_04_30_mlms000.zip"),
    )
    out = {
        "false_alarm_check": {"recording": quiet.name, **false_alarms(quiet, quiet.frames[::30])},
        "processing_time": {
            "recording": busy.name,
            "sensor_frame_period_ms": 33.3,
            "note": "one process, one BLAS thread, file reading excluded; offline measurement, not a real-time claim",
            "ca": timing(busy, busy.frames[100:160], "ca", phases),
            "os": timing(busy, busy.frames[100:160], "os", phases),
        },
        "peak_memory_mb": round(
            getattr(psutil.Process().memory_info(), "peak_wset", psutil.Process().memory_info().rss) / 1e6
        ),
        "machine": {
            "cpu": platform.processor(),
            "logical_cores": os.cpu_count(),
            "system": platform.platform(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
