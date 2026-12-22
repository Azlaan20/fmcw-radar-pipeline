"""Figures of the measured-data evaluation, drawn from the result files, the peak files and one raw frame.

python scripts/plot_uw.py --data-dir data/uw --peaks data/uw_peaks --out docs/figures/measured
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from run_uw_benchmark import ROOT, Recording, bursts, pipeline_config, pool_counts, score_detector, score_tracker

from radarpipe import RadarPipeline
from radarpipe.datasets import UWRecording, uw_radar_config
from radarpipe.datasets.uw import FRAME_PERIOD
from radarpipe.evaluation import rates, summarise_tracks
from radarpipe.tracking import MultiTargetTracker

plt.rcParams.update({"figure.dpi": 120, "font.size": 9, "axes.grid": True, "grid.alpha": 0.3})
BLUE, ORANGE, GREEN, GREY = "#0072B2", "#D55E00", "#009E73", "0.55"


def fig_frame(conf, data_dir, out, name="2019_05_29_pbms007", k=450):
    cfg, det = uw_radar_config(), conf["detectors"]["os_tuned"]
    rec = UWRecording(data_dir / f"{name}.zip")
    pipe = RadarPipeline(cfg, pipeline_config(det), FRAME_PERIOD, channel_phases=np.radians(conf["channel_phases_deg"]))
    pipe.pcfg.moving_threshold = 0.13
    res, lab = pipe.process(rec.raw(k)), rec.labels(k)
    fig, ax = plt.subplots(1, 2, figsize=(9.4, 3.9))
    p = res.cube.power_db - np.median(res.cube.power_db)
    im = ax[0].imshow(
        p,
        aspect="auto",
        origin="lower",
        cmap="viridis",
        vmin=0,
        vmax=35,
        extent=[0, cfg.range_axis[-1], cfg.velocity_axis[0], cfg.velocity_axis[-1]],
    )
    d = res.detections
    ax[0].scatter(
        cfg.range_axis[d[:, 1]],
        cfg.velocity_axis[d[:, 0]],
        s=22,
        facecolors="none",
        edgecolors="w",
        lw=0.9,
        label="OS-CFAR detections",
    )
    ax[0].set(
        xlabel="range [m]", ylabel="radial velocity [m/s]", title=f"Measured range-Doppler map, frame {k}", ylim=(-4, 4)
    )
    ax[0].grid(False)
    ax[0].legend(fontsize=7, loc="lower right")
    fig.colorbar(im, ax=ax[0], label="power above median [dB]")
    m = pipe.moving(res.points)
    ax[1].scatter(m[:, 0], m[:, 1], s=14, color=GREY, label="moving radar points")
    ax[1].scatter(
        [c.x for c in res.clusters],
        [c.y for c in res.clusters],
        marker="o",
        s=70,
        facecolors="none",
        edgecolors=BLUE,
        lw=1.6,
        label="clusters",
    )
    ax[1].scatter(lab[:, 2], lab[:, 3], marker="x", s=50, color=ORANGE, lw=1.8, label="camera labels")
    ax[1].set(
        xlabel="x [m]", ylabel="y [m]", xlim=(-14, 14), ylim=(0, 26), title="Same frame from above", aspect="equal"
    )
    ax[1].legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(out / "frame.png")
    plt.close(fig)


def fig_tracks(conf, peaks, out, name="2019_05_09_mlms003", span=(300, 600)):
    rec = Recording(peaks, name, conf)
    det, trk = conf["detectors"][conf["primary_detector"]], conf["trackers"][conf["primary_tracker"]]
    tracker, hist = MultiTargetTracker(pipeline_config(det, trk), FRAME_PERIOD), {}
    for k, cl in zip(rec.frames, rec.clusters(det)):
        for t in tracker.step(cl):
            if span[0] <= k < span[1] and rec.inside(t.x[None, :2])[0]:
                hist.setdefault(t.tid, []).append(t.x[:2].copy())
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    for j, h in enumerate(hist.values()):
        ax.plot(*np.array(h).T, color=BLUE, lw=1.6, label="radar tracks" if j == 0 else None)
    lab = np.vstack([np.column_stack([rec.labels[k], rec.moving(k)]) for k in rec.frames if span[0] <= k < span[1]])
    for flag, col, text in ((1, ORANGE, "labels, moving"), (0, "0.4", "labels, slower than 0.5 m/s")):
        q = lab[lab[:, 6] == flag]
        ax.scatter(q[:, 2], q[:, 3], s=3, color=col, label=text, zorder=3 if flag else 1)
    ax.set(
        xlabel="x [m]",
        ylabel="y [m]",
        aspect="equal",
        xlim=(-20, 20),
        ylim=(0, 26),
        title=f"{name}, 10 s: tracks and camera labels",
    )
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(out / "tracks.png")
    plt.close(fig)


def fig_operating_curve(conf, peaks, held, out):
    recs = [Recording(peaks, n, conf) for n in conf["splits"]["development"]]
    fig, ax = plt.subplots(figsize=(5.4, 3.7))
    for kind, col in (("ca", ORANGE), ("os", BLUE)):
        pts = []
        for p in (1e-3, 1e-6, 1e-9, 1e-14, 1e-20, 1e-28):
            r = rates(
                pool_counts([score_detector(x, {"kind": kind, "pfa": p, "looks": 8, "dbscan_eps": 1.5}) for x in recs])
            )
            pts.append((r["unmatched_per_frame"], r["recall"]))
        ax.plot(*np.array(pts).T, "o-", ms=3.5, color=col, label=f"{kind.upper()}-CFAR, threshold sweep (development)")
    for n, mk in (("ca_original", "^"), ("os_original", "s"), ("os_tuned", "D"), ("os_8look", "v")):
        d = held["detectors"][n]
        ax.plot(d["unmatched_per_frame"], d["recall"], mk, color=GREEN, ms=7, label=f"{n} (held-out)")
    ax.set(
        xlabel="clusters without labelled partner, per frame",
        ylabel="recall of moving objects (2 m)",
        xlim=(0, 1),
        ylim=(0.5, 1),
        title="Detection performance on measured data",
    )
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(out / "detection_curve.png")
    plt.close(fig)


def fig_recordings(conf, peaks, held, out):
    names = conf["splits"]["heldout"]
    fig, ax = plt.subplots(1, 2, figsize=(9.4, 3.3), sharey=True)
    x = np.arange(len(names))
    for i, (d, c) in enumerate((("ca_original", ORANGE), ("os_original", GREY), ("os_tuned", BLUE))):
        ax[0].bar(
            x + 0.27 * (i - 1), [held["detectors"][d]["recall_per_recording"][n] for n in names], 0.25, color=c, label=d
        )
    ax[0].axhline(0.8, color="k", lw=0.8, ls="--", label="threshold A1 (pooled)")
    ax[0].set(ylabel="score", ylim=(-0.3, 1.25), title="Detection recall of moving objects")
    for i, (t, c) in enumerate((("doppler_ekf_original", GREY), ("doppler_ekf_tuned", BLUE))):
        ax[1].bar(
            x + 0.3 * (i - 0.5), [held["tracker_mota_per_recording"][t][n] for n in names], 0.28, color=c, label=t
        )
    ax[1].axhline(0.6, color="k", lw=0.8, ls="--", label="threshold A5 (pooled)")
    ax[1].set(title="Tracker MOTA")
    for a in ax:
        a.set_xticks(x, [n[5:].replace("_", "-", 1).replace("_", "\n") for n in names], fontsize=7)
        a.legend(fontsize=7, loc="upper center", ncols=2)
    fig.tight_layout()
    fig.savefig(out / "heldout_recordings.png")
    plt.close(fig)


def fig_gaps(conf, peaks, out):
    recs, best = [Recording(peaks, n, conf) for n in conf["splits"]["heldout"]], conf["trackers"]
    det = conf["detectors"][conf["primary_detector"]]
    cl, lengths = [r.clusters(det) for r in recs], (0, 5, 10, 20, 30, 45)
    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    blank = lambda c, n: [[] if i in b else q for b in [bursts(len(c), n)] for i, q in enumerate(c)]
    rec_of = lambda f: [summarise_tracks([f(r, c, n) for r, c in zip(recs, cl)])["recall"] for n in lengths]
    s = np.array(lengths) * FRAME_PERIOD
    ax.plot(
        s,
        rec_of(lambda r, c, n: score_tracker(r, c, best["doppler_ekf_tuned"], drop=bursts(len(c), n))),
        "o-",
        color=GREEN,
        label="frames missing, time step known",
    )
    ax.plot(
        s,
        rec_of(lambda r, c, n: score_tracker(r, blank(c, n), best["doppler_ekf_tuned"])),
        "s-",
        color=BLUE,
        label="frames without detections, 6 misses allowed",
    )
    ax.plot(
        s,
        rec_of(lambda r, c, n: score_tracker(r, blank(c, n), best["doppler_ekf_tuned_long_coasting"])),
        "D-",
        color=ORANGE,
        label="frames without detections, 30 misses allowed",
    )
    ax.set(
        xlabel="length of the synthetic gap, once every 5 s [s]",
        ylabel="track recall",
        ylim=(0.6, 1),
        title="Synthetic gaps in measured recordings (held-out)",
    )
    ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(out / "gaps.png")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", type=Path, default=ROOT / "data" / "uw")
    ap.add_argument("--peaks", type=Path, default=ROOT / "data" / "uw_peaks")
    ap.add_argument("--out", type=Path, default=ROOT / "docs" / "figures" / "measured")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    conf = json.loads((ROOT / "configs" / "uw_benchmark.json").read_text())
    held = json.loads((ROOT / "results" / "uw_heldout.json").read_text())
    fig_frame(conf, args.data_dir, args.out)
    fig_tracks(conf, args.peaks, args.out)
    fig_recordings(conf, args.peaks, held, args.out)
    fig_operating_curve(conf, args.peaks, held, args.out)
    fig_gaps(conf, args.peaks, args.out)


if __name__ == "__main__":
    main()
