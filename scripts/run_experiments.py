"""Reproduce every figure and number in the README.

    python scripts/run_experiments.py --out docs/figures

Runs in about a minute on a laptop CPU.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from radarpipe import PipelineConfig, RadarConfig, RadarPipeline, Target, synthesize_frame, urban_scenario
from radarpipe.cfar import ca_alpha, ca_cfar, os_cfar, theoretical_pd_ca
from radarpipe.metrics import match_detections, ospa
from radarpipe.pipeline import detect
from radarpipe.processing import estimate_azimuth, range_doppler

plt.rcParams.update({"figure.dpi": 120, "font.size": 9, "axes.grid": True, "grid.alpha": 0.3})


def run_scenario(cfg, pcfg, n_frames=120, seed=1):
    sc = urban_scenario(seed)
    rng = np.random.default_rng(seed)
    pipe = RadarPipeline(cfg, pcfg, sc.frame_period)
    log = {"truth": [], "tracks": [], "points": [], "ospa": [], "tp": 0, "fn": 0, "fp": 0}
    snapshot = None
    for k, targets, clutter in sc.frames(n_frames):
        res = pipe.process(synthesize_frame(cfg, targets + clutter, rng))
        T = np.array([[t.x, t.y] for t in targets])
        E = np.array([t.x[:2] for t in res.tracks]).reshape(-1, 2)
        log["truth"].append(T)
        log["tracks"].append({t.tid: t.x[:2].copy() for t in res.tracks})
        log["points"].append(res.points)
        log["ospa"].append(ospa(T, E, c=5.0))
        C = np.array([[c.x, c.y] for c in res.clusters]).reshape(-1, 2)
        tp, fn, fp = match_detections(T, C, radius=2.5)
        log["tp"] += tp
        log["fn"] += fn
        log["fp"] += fp
        if k == 40:
            snapshot = res
    return log, snapshot


def fig_range_doppler(cfg, res, out):
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    ext = [cfg.range_axis[0], cfg.range_axis[-1], cfg.velocity_axis[0], cfg.velocity_axis[-1]]
    im = ax.imshow(
        res.cube.power_db,
        aspect="auto",
        origin="lower",
        extent=ext,
        cmap="viridis",
        vmin=-5,
        vmax=np.percentile(res.cube.power_db, 99.95),
    )
    d, r = res.detections[:, 0], res.detections[:, 1]
    ax.scatter(
        cfg.range_axis[r],
        cfg.velocity_axis[d],
        s=18,
        facecolors="none",
        edgecolors="r",
        lw=0.8,
        label="CFAR detections",
    )
    ax.set_xlabel("range [m]")
    ax.set_ylabel("radial velocity [m/s]")
    ax.set_title("Range-Doppler map (MTI on, 8 virtual channels integrated)")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(False)
    fig.colorbar(im, ax=ax, label="power [dB re noise]")
    fig.tight_layout()
    fig.savefig(out / "range_doppler.png")
    plt.close(fig)


def fig_birdseye(log, out):
    fig, ax = plt.subplots(figsize=(5.2, 5.6))
    pts = np.vstack([p for p in log["points"] if len(p)])
    ax.scatter(pts[:, 0], pts[:, 1], s=2, c="0.75", label="radar points (all frames)")
    truth = np.stack(log["truth"])
    for i in range(truth.shape[1]):
        ax.plot(truth[:, i, 0], truth[:, i, 1], "k--", lw=1, label="ground truth" if i == 0 else None)
    tracks: dict[int, list] = {}
    for frame in log["tracks"]:
        for tid, xy in frame.items():
            tracks.setdefault(tid, []).append(xy)
    for j, (tid, xs) in enumerate(t for t in tracks.items() if len(t[1]) > 5):
        xs = np.array(xs)
        ax.plot(xs[:, 0], xs[:, 1], lw=2, label="confirmed tracks" if j == 0 else None)
    ax.plot(0, 0, "r^", ms=9, label="radar")
    ax.set_xlim(-16, 16)
    ax.set_ylim(0, 45)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m] (boresight)")
    ax.set_title("Urban scene: points, tracks and ground truth")
    ax.legend(loc="upper left", fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "birdseye_tracks.png")
    plt.close(fig)


def cfar_monte_carlo(n_trials=20000, seed=0):
    """Validate the CFAR detectors against theory on exponential (square-law) noise.

    For Pd only the cell under test matters, so each trial draws the training
    cells and the Swerling-1 target cell directly and applies the same
    threshold rule as ca_cfar / os_cfar (vectorised over trials). Pfa is
    measured with the full 2-D detectors on target-free maps.
    """
    from radarpipe.cfar import os_alpha

    rng = np.random.default_rng(seed)
    guard, train, pfa = (2, 2), (8, 4), 1e-3
    n_train = (2 * (guard[1] + train[1]) + 1) * (2 * (guard[0] + train[0]) + 1) - (2 * guard[1] + 1) * (
        2 * guard[0] + 1
    )
    rank = round(0.75 * n_train)
    a_ca, a_os = ca_alpha(n_train, pfa), os_alpha(n_train, rank, pfa)
    snr_db = np.arange(0, 27, 2)
    pd = {"ca": [], "os": []}
    for s in snr_db:
        noise = rng.exponential(1.0, size=(n_trials, n_train))
        cut = rng.exponential(1.0 + 10 ** (s / 10), size=n_trials)
        pd["ca"].append(float(np.mean(cut > a_ca * noise.mean(axis=1))))
        kth = np.partition(noise, rank - 1, axis=1)[:, rank - 1]
        pd["os"].append(float(np.mean(cut > a_os * kth)))
    fa = {"ca": 0, "os": 0}
    cells = 0
    for _ in range(40):
        m = rng.exponential(1.0, size=(128, 128))
        fa["ca"] += int(ca_cfar(m, guard, train, pfa).sum())
        fa["os"] += int(os_cfar(m, guard, train, pfa).sum())
        cells += m.size
    theory = theoretical_pd_ca(10 ** (snr_db / 10), n_train, pfa)
    return snr_db, pd, theory, {k: v / cells for k, v in fa.items()}, pfa


def fig_cfar(snr_db, pd, theory, out):
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    ax.plot(snr_db, theory, "k-", lw=1.2, label="CA-CFAR theory (Swerling 1)")
    ax.plot(snr_db, pd["ca"], "o", ms=4, label="CA-CFAR, Monte Carlo")
    ax.plot(snr_db, pd["os"], "s", ms=4, label="OS-CFAR, Monte Carlo")
    ax.set_xlabel("SNR [dB]")
    ax.set_ylabel("probability of detection")
    ax.set_title(r"CFAR validation, $P_{fa}=10^{-3}$, 248 training cells")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "cfar_pd_vs_snr.png")
    plt.close(fig)


def masking_test(cfg, n=40, seed=3):
    """Two close targets with 20 dB RCS difference: does the weak one survive?"""
    rng = np.random.default_rng(seed)
    found = {"ca": 0, "os": 0}
    for _ in range(n):
        strong = Target(0.0, 20.0, 0.0, 3.0, rcs=100.0)
        weak = Target(0.3, 21.2, 0.0, 3.0, rcs=0.5)
        cube = range_doppler(cfg, synthesize_frame(cfg, [strong, weak], rng), remove_static=True)
        r_weak = round(weak.range / cfg.range_resolution)
        for kind in found:
            det = detect(cfg, PipelineConfig(cfar_kind=kind), cube)
            found[kind] += bool(np.any(np.abs(det[:, 1] - r_weak) <= 1))
    return {k: v / n for k, v in found.items()}


def tdm_angle_study(cfg, seed=5):
    """Azimuth error with and without TDM Doppler phase compensation."""
    rng = np.random.default_rng(seed)
    vels = np.linspace(-11, 11, 23)
    az_true = np.deg2rad(20.0)
    err = {"compensated": [], "uncompensated": []}
    for v in vels:
        r = 20.0
        tgt = Target(r * np.sin(az_true), r * np.cos(az_true), v * np.sin(az_true), v * np.cos(az_true), rcs=10.0)
        cube = range_doppler(cfg, synthesize_frame(cfg, [tgt], rng))
        d, rb = np.unravel_index(np.argmax(cube.power_db), cube.power_db.shape)
        snap = cube.data[:, d, rb]
        vel = cfg.velocity_axis[d]
        err["compensated"].append(np.rad2deg(estimate_azimuth(cfg, snap, vel)) - 20.0)
        err["uncompensated"].append(np.rad2deg(estimate_azimuth(cfg, snap, None)) - 20.0)
    return vels, err


def fig_tdm(vels, err, out):
    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    ax.plot(vels, err["uncompensated"], "o-", ms=3, label="without TDM compensation")
    ax.plot(vels, err["compensated"], "s-", ms=3, label="with TDM compensation")
    ax.set_xlabel("radial velocity [m/s]")
    ax.set_ylabel("azimuth error [deg]")
    ax.set_title("TDM-MIMO: Doppler-induced angle error (target at 20 deg)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "tdm_angle_error.png")
    plt.close(fig)


def fig_ospa(log_ca, log_os, out):
    fig, ax = plt.subplots(figsize=(5.4, 2.8))
    ax.plot(log_ca["ospa"], label="CA-CFAR front end")
    ax.plot(log_os["ospa"], label="OS-CFAR front end", alpha=0.8)
    ax.set_xlabel("frame (50 ms)")
    ax.set_ylabel("OSPA [m] (c = 5 m)")
    ax.set_title("Multi-target tracking error over time")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "ospa.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="docs/figures")
    ap.add_argument("--frames", type=int, default=120)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    cfg = RadarConfig()
    results = {"radar": cfg.summary()}

    log_ca, snap = run_scenario(cfg, PipelineConfig(cfar_kind="ca"), args.frames)
    log_os, _ = run_scenario(cfg, PipelineConfig(cfar_kind="os"), args.frames)
    log_nd, _ = run_scenario(cfg, PipelineConfig(cfar_kind="ca", use_doppler=False), args.frames)
    fig_range_doppler(cfg, snap, out)
    fig_birdseye(log_ca, out)
    fig_ospa(log_ca, log_os, out)
    for name, log in (
        ("ca_cfar_doppler_ekf", log_ca),
        ("os_cfar_doppler_ekf", log_os),
        ("ca_cfar_position_only_kf", log_nd),
    ):
        steady = log["ospa"][10:]
        results[f"tracking_{name}"] = {
            "mean_ospa_m": round(float(np.mean(steady)), 3),
            "track_ids_created": len({tid for f in log["tracks"] for tid in f}),
            "object_recall": round(log["tp"] / (log["tp"] + log["fn"]), 3),
            "false_clusters_per_frame": round(log["fp"] / args.frames, 3),
        }

    snr_db, pd, theory, pfa_meas, pfa = cfar_monte_carlo()
    fig_cfar(snr_db, pd, theory, out)
    results["cfar"] = {
        "design_pfa": pfa,
        "measured_pfa": {k: float(f"{v:.2e}") for k, v in pfa_meas.items()},
        "max_abs_pd_error_ca_vs_theory": round(float(np.max(np.abs(np.array(pd["ca"]) - theory))), 3),
    }
    results["masking_weak_target_found"] = masking_test(cfg)

    vels, err = tdm_angle_study(cfg)
    fig_tdm(vels, err, out)
    results["tdm_max_abs_angle_error_deg"] = {k: round(float(np.max(np.abs(v))), 2) for k, v in err.items()}

    (out / "results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
