"""Figures of the third protocol: results per recording, a range-angle map of a recorded frame, and a failure.

python scripts/plot_v3.py --data-dir data/uw --peaks data/uw_peaks --out docs/figures/measured
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from run_uw_benchmark import ROOT, Recording, pipeline_config

from radarpipe.calibration import apply_calibration
from radarpipe.datasets import UWRecording, uw_radar_config
from radarpipe.datasets.uw import FRAME_PERIOD
from radarpipe.evaluation import match
from radarpipe.processing import range_doppler
from radarpipe.tracking import MultiTargetTracker

BLUE, ORANGE, GREY = "#0072B2", "#D55E00", "0.55"


def tracks_of(rec: Recording, conf: dict) -> dict[int, np.ndarray]:
    det = conf["detectors"][conf["primary_detector"]]
    tracker = MultiTargetTracker(pipeline_config(det, conf["trackers"][conf["primary_tracker"]]), FRAME_PERIOD)
    out = {}
    for k, clusters in zip(rec.frames, rec.clusters(det)):
        xy = np.array([t.x[:2] for t in tracker.step(clusters)]).reshape(-1, 2)
        out[int(k)] = xy[rec.inside(xy)]
    return out


def fig_recordings(result: dict, out: Path) -> None:
    old, new = (result["tracker_mota_per_recording"][k] for k in ("version 0.2: os_tuned + doppler_ekf_tuned", "v3"))
    names = sorted((n for n in new if new[n] is not None), key=lambda n: new[n])
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    for j, n in enumerate(names):
        ax.plot([old[n], new[n]], [j, j], color="0.8", lw=2, zorder=1)
    ax.scatter(
        [old[n] for n in names], range(len(names)), color=ORANGE, marker="s", s=34, label="version 0.2", zorder=2
    )
    ax.scatter([new[n] for n in names], range(len(names)), color=BLUE, s=42, label="new tracker", zorder=3)
    ax.axvline(0.6, color="0.4", ls="--", lw=1)
    ax.text(0.58, 0.05, "limit for all together, 0.60", fontsize=7, color="0.35", ha="right", va="center")
    ax.set_yticks(range(len(names)), [n[5:].replace("_", "-", 1).replace("_", " ") for n in names])
    ax.set(
        xlabel="MOTA (1 = no error, below 0 = more errors than objects)",
        title="Twelve new recordings, ten with moving labels",
    )
    ax.grid(axis="x", alpha=0.3)
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(out / "v3_recordings.png")
    plt.close(fig)


def fig_range_angle(conf: dict, data: Path, out: Path, name: str = "2019_05_29_pbms007", k: int = 450) -> None:
    """Conventional beamforming over the eight channels, strongest Doppler bin of each range."""
    cfg, rec = uw_radar_config(), UWRecording(data / f"{name}.zip")
    cube = range_doppler(cfg, rec.raw(k), remove_static=True)
    x = apply_calibration(cube.data, np.radians(conf["channel_phases_deg"]))
    angle = np.radians(np.linspace(-60, 60, 181))
    steer = np.exp(-1j * np.pi * np.outer(np.sin(angle), np.arange(cfg.n_virtual)))
    best = cube.power_db.argmax(axis=0)
    cells = x[:, best, np.arange(x.shape[2])]
    tx = np.repeat(np.arange(cfg.n_tx), cfg.n_rx)
    cells = cells * np.exp(-1j * 4 * np.pi * np.outer(tx, cfg.velocity_axis[best]) * cfg.chirp_period / cfg.wavelength)
    p = 20 * np.log10(np.abs(steer @ cells) + 1e-9)
    use = cfg.range_axis <= 25
    r, p = cfg.range_axis[use], p[:, use] - np.median(p)
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    xx, yy = np.outer(np.sin(angle), r), np.outer(np.cos(angle), r)
    im = ax.pcolormesh(xx, yy, p, cmap="viridis", vmin=0, vmax=35, shading="gouraud", rasterized=True)
    lab = rec.labels(k)
    ax.scatter(lab[:, 2], lab[:, 3], s=110, facecolors="none", edgecolors="w", lw=1.4, label="camera labels")
    ax.set(
        xlabel="x [m]", ylabel="y [m]", aspect="equal", title=f"Range-angle map of a recorded frame ({name[5:]}, {k})"
    )
    ax.legend(fontsize=8, loc="lower left", facecolor="0.25", labelcolor="w")
    fig.colorbar(im, ax=ax, label="power above median [dB]")
    fig.tight_layout()
    fig.savefig(out / "range_angle.png")
    plt.close(fig)


def fig_failure(conf: dict, peaks: Path, out: Path, name: str = "2019_05_09_pcms002") -> None:
    """The second worst recording with more than 1,000 labels: where the errors are."""
    rec = Recording(peaks, name, conf)
    missed, extra = [], []
    for k, xy in tracks_of(rec, conf).items():
        lab, moving = rec.labels[k], rec.moving(k)
        pairs = match(lab[:, 2:4], xy, conf["gate_m"])
        hit, used = {i for i, _ in pairs}, {j for _, j in pairs}
        missed += [row[2:4] for i, row in enumerate(lab) if moving[i] and i not in hit]
        extra += [p for j, p in enumerate(xy) if j not in used]
    fig, ax = plt.subplots(figsize=(5.8, 4.6))
    ax.scatter(*np.array(extra).T, s=6, color=ORANGE, alpha=0.4, lw=0, label=f"track without a label ({len(extra)})")
    ax.scatter(
        *np.array(missed).T, s=6, color=BLUE, alpha=0.6, lw=0, label=f"moving label without a track ({len(missed)})"
    )
    ax.set(
        xlabel="x [m]",
        ylabel="y [m]",
        aspect="equal",
        xlim=(-20, 20),
        ylim=(0, 26),
        title=f"Errors in {name[5:]}, all frames",
    )
    ax.legend(fontsize=8, loc="lower left", markerscale=2)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "v3_failure.png")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", type=Path, default=ROOT / "data" / "uw")
    ap.add_argument("--peaks", type=Path, default=ROOT / "data" / "uw_peaks")
    ap.add_argument("--out", type=Path, default=ROOT / "docs" / "figures" / "measured")
    a = ap.parse_args()
    plt.rcParams.update({"figure.dpi": 120, "font.size": 9})
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})
    conf = json.loads((ROOT / "configs" / "uw_benchmark_v3.json").read_text())
    result = json.loads((ROOT / "results" / "uw_v3_heldout.json").read_text())
    fig_recordings(result, a.out)
    fig_range_angle(conf, a.data_dir, a.out)
    fig_failure(conf, a.peaks, a.out)


if __name__ == "__main__":
    main()
