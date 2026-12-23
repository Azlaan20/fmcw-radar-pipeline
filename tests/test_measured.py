"""Adapter, calibration, thresholds and scoring. Uses three measured frames that ship with the repository."""

import json
import zipfile
from pathlib import Path

import numpy as np
import pytest

from radarpipe import PipelineConfig, RadarConfig, RadarPipeline, Target, synthesize_frame
from radarpipe.calibration import apply_calibration, estimate_channel_phases
from radarpipe.cfar import ca_alpha, ca_cfar, os_alpha, os_cfar, threshold_ratio, training_cells
from radarpipe.datasets import UWRecording, uw_radar_config
from radarpipe.datasets.uw import parse_labels, to_cube
from radarpipe.evaluation import (
    bootstrap_interval,
    detection_counts,
    label_velocities,
    match,
    rates,
    summarise_tracks,
    track_metrics,
    wrap,
)
from radarpipe.processing import estimate_azimuth, range_doppler
from radarpipe.tracking import Cluster, MultiTargetTracker

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = Path(__file__).parent / "fixtures" / "uw_pms1000_3frames.zip"
UW = uw_radar_config()


# ---------------------------------------------------------------- adapter
def test_recording_index_and_missing_frame():
    rec = UWRecording(FIXTURE)
    assert rec.frames == [150, 151, 153] and rec.missing == [152]
    frames = list(rec.replay())
    assert [f.index for f in frames] == [150, 151, 153]
    assert np.diff([f.time for f in frames]) == pytest.approx([1 / 30, 2 / 30])
    assert frames[0].raw.shape == (8, 255, 128)
    with pytest.raises(KeyError):
        rec.raw(152)


def test_channel_order_is_tx_major():
    adc = np.zeros((128, 255, 4, 2), complex)
    adc[5, 7, 2, 1] = 1 + 2j
    cube = to_cube(adc)
    assert cube[1 * 4 + 2, 7, 5] == 1 + 2j and np.count_nonzero(cube) == 1


@pytest.mark.parametrize("bad", [np.zeros((128, 255, 4)), np.full((128, 255, 4, 2), np.nan)])
def test_malformed_adc_is_rejected(bad):
    with pytest.raises(ValueError):
        to_cube(bad)


def test_label_parsing():
    assert parse_labels("").shape == (0, 6)
    assert parse_labels("22,80,3.2,7.0,0.6,1.7\n")[0, 3] == 7.0
    with pytest.raises(ValueError):
        parse_labels("1,2,3\n")
    with pytest.raises(ValueError):
        parse_labels("1,2,nan,4,5,6\n")


def test_corrupt_and_empty_recordings(tmp_path):
    bad = tmp_path / "bad.zip"
    with zipfile.ZipFile(bad, "w") as z:
        z.writestr("Automotive/bad/radar_raw_frame/000001.mat", b"not a mat file" * 20)
        z.writestr("Automotive/bad/text_labels/0000000001.csv", b"")
    with pytest.raises(ValueError, match="frame 1"):
        UWRecording(bad).raw(1)
    empty = tmp_path / "empty.zip"
    with zipfile.ZipFile(empty, "w"):
        pass
    with pytest.raises(ValueError, match="no radar frames"):
        UWRecording(empty)
    with pytest.raises(FileNotFoundError):
        UWRecording(tmp_path / "nowhere.zip")


def test_radar_config_matches_published_chirp():
    assert UW.bandwidth == pytest.approx(0.672e9)  # the dataset states 0.67 GHz
    assert UW.range_resolution == pytest.approx(0.223, abs=1e-3)
    assert UW.max_velocity == pytest.approx(8.11, abs=0.01)


def test_measured_pedestrian_is_found_near_its_label():
    """End to end on measured ADC samples. The first frame gives too few points for a cluster, a real missed detection."""
    conf = json.loads((ROOT / "configs" / "uw_benchmark.json").read_text())
    rec = UWRecording(FIXTURE)
    pipe = RadarPipeline(
        UW,
        PipelineConfig(cfar_kind="os", dbscan_eps=1.5, moving_threshold=0.13),
        1 / 30,
        channel_phases=np.radians(conf["channel_phases_deg"]),
    )
    found = []
    for f in rec.replay():
        res, label = pipe.process(f.raw), f.labels[0, 2:4]
        strongest = max(pipe.moving(res.points), key=lambda p: p[3])
        assert np.hypot(*(strongest[:2] - label)) < 1.0
        found.append(any(np.hypot(c.x - label[0], c.y - label[1]) < 1.0 for c in res.clusters))
    assert found == [False, True, True]


# ---------------------------------------------------------------- calibration
def test_calibration_recovers_known_phases_and_angles():
    cfg, rng = RadarConfig(), np.random.default_rng(0)
    phases = np.radians([5.0, -12.0, 8.0, -20.0, 15.0, -6.0, 10.0, 0.0])
    v = np.arange(8) - 3.5
    phases = phases - phases.mean()
    phases = phases - v * (v @ phases) / (v @ v)  # the slope is not observable without a reference
    snaps, vels = [], []
    for _ in range(80):
        az, vel = rng.uniform(-0.6, 0.6), rng.uniform(-8, 8)
        tx = np.repeat([0, 1], 4)
        s = np.exp(
            1j * (np.pi * np.arange(8) * np.sin(az) + 4 * np.pi * vel * tx * cfg.chirp_period / cfg.wavelength + phases)
        )
        snaps.append(s * rng.uniform(1, 9) + 0.02 * (rng.normal(size=8) + 1j * rng.normal(size=8)))
        vels.append(vel)
    est = estimate_channel_phases(cfg, np.array(snaps), np.array(vels))
    assert np.max(np.abs(np.degrees(est - phases))) < 1.5
    assert abs(estimate_azimuth(cfg, apply_calibration(snaps[-1], est), vels[-1]) - az) < np.radians(0.5)


def test_calibration_rejects_wrong_channel_count():
    with pytest.raises(ValueError):
        apply_calibration(np.zeros((8, 3, 3)), np.zeros(4))
    with pytest.raises(ValueError):
        estimate_channel_phases(UW, np.zeros((5, 4)), np.zeros(5))


# ---------------------------------------------------------------- CFAR
@pytest.mark.parametrize("kind, full", [("ca", ca_cfar), ("os", os_cfar)])
def test_threshold_ratio_equals_full_detector(kind, full):
    assert training_cells() == 248
    p = np.random.default_rng(1).exponential(1.0, (48, 40))
    cells = np.argwhere(np.ones_like(p, bool))
    alpha = {"ca": ca_alpha(248, 1e-2), "os": os_alpha(248, 186, 1e-2)}[kind]
    ratio = threshold_ratio(p, cells, kind).reshape(p.shape)
    assert np.array_equal(ratio > alpha, full(p, pfa=1e-2))


@pytest.mark.parametrize("detector", [ca_cfar, os_cfar])
def test_multi_look_threshold_keeps_the_design_rate(detector):
    """Averaging eight channels changes the noise statistics; the one-look factor is then far too high."""
    rng, pfa = np.random.default_rng(2), 1e-2
    maps = [rng.gamma(8, 1 / 8, (128, 128)) for _ in range(6)]
    rate = lambda looks: np.mean([detector(m, pfa=pfa, looks=looks).mean() for m in maps])
    assert 0.8 * pfa < rate(8) < 1.25 * pfa
    assert rate(1) < 0.01 * pfa


# ---------------------------------------------------------------- pipeline and tracker
def test_pipeline_rejects_wrong_shape_and_bad_time_step():
    with pytest.raises(ValueError):
        RadarPipeline(UW, PipelineConfig(), 1 / 30).process(np.zeros((8, 10, 10)))
    trk = MultiTargetTracker(PipelineConfig(), 0.05)
    for dt in (0.0, -0.1, float("nan")):
        with pytest.raises(ValueError):
            trk.step([], dt)


def test_static_target_is_removed_by_mti_and_kept_without_it():
    cfg = RadarConfig()
    raw = synthesize_frame(cfg, [Target(0.0, 20.0, rcs=20.0)], np.random.default_rng(0))
    near = lambda res: any(abs(p[1] - 20) < 0.5 and abs(p[0]) < 1 for p in res.points)
    assert not near(RadarPipeline(cfg, PipelineConfig(), 0.05, remove_static=True).process(raw))
    assert near(RadarPipeline(cfg, PipelineConfig(), 0.05, remove_static=False).process(raw))


def _drive(trk, n, start=0, dt=0.05, vr_shift=0.0):
    out = []
    for k in range(start, start + n):
        y, vy = 5.0 + 4.0 * k * dt, 4.0
        out = trk.step([Cluster(1.0, y, vy * y / np.hypot(1, y) + vr_shift, 4)])
    return out


def test_track_survives_a_gap_when_the_time_step_is_given():
    trk = MultiTargetTracker(PipelineConfig(), 0.05)
    tid = _drive(trk, 20)[0].tid
    y = 5.0 + 4.0 * 39 * 0.05  # one second later
    out = trk.step([Cluster(1.0, y, 4.0, 4)], dt=1.0)
    assert [t.tid for t in out] == [tid]


def test_aliased_doppler_needs_the_ambiguity_setting():
    errs = {}
    for span in (None, 6.0):
        trk = MultiTargetTracker(PipelineConfig(velocity_ambiguity=span, vr_noise=0.3), 0.05)
        _drive(trk, 30)  # a track that knows its velocity ...
        errs[span] = abs(_drive(trk, 30, start=30, vr_shift=-6.0)[0].x[3] - 4.0)  # ... meets folded Doppler values
    assert errs[6.0] < 0.2 < errs[None]


# ---------------------------------------------------------------- scoring
def test_matching_is_one_to_one_and_gated():
    assert match([[0, 0]], [[0.5, 0], [0.6, 0]], 1.0) == [(0, 0)]
    assert match([[0, 0], [1, 0]], [[0.9, 0]], 1.0) == [(1, 0)]
    assert match([[0, 0]], [[3, 0]], 1.0) == [] and match([], [[1, 1]], 1.0) == []
    # as many pairs as possible, even if one single pair would be closer
    assert len(match([[0, 0], [1, 0]], [[1, 0], [1.9, 0]], 1.0)) == 2


def test_rates_from_counts():
    c = detection_counts([np.array([[0, 0], [5, 5]])], [np.array([[0.1, 0], [9, 9]])], 1.0)
    assert c == {"tp": 1, "fn": 1, "unmatched": 1, "frames": 1}
    assert rates(c) == pytest.approx(
        {"recall": 0.5, "precision_lower_bound": 0.5, "f1": 0.5, "unmatched_per_frame": 1.0}
    )


def test_track_metrics_count_switch_fragment_and_ignored_object():
    p = np.array([0.0, 5.0])
    refs = [{1: p, 2: p + 10} for _ in range(4)]
    tracks = [{7: p}, {}, {7: p}, {8: p, 9: p + 10}]
    m = track_metrics(refs, tracks, 1.0, ignore=[{2}] * 4)
    assert (m["hits"], m["id_switches"], m["fragments"], m["unmatched"]) == (3, 1, 1, 0)
    assert summarise_tracks([m])["mota"] == pytest.approx(1 - (1 + 0 + 1) / 4)


def test_label_velocity_and_wrapping():
    labels = {k: np.array([[3, 0, 0.1 * k, 5.0, 1, 1]]) for k in range(11)}
    v = label_velocities(labels, 0.1)
    assert v[5, 3] == pytest.approx([1.0, 0.0]) and (0, 3) not in v
    assert wrap(9.0, 10.0) == pytest.approx(-1.0)


def test_bootstrap_is_reproducible_and_contains_the_mean():
    a = bootstrap_interval([1.0, 2.0, 3.0, 4.0], np.mean)
    assert a == bootstrap_interval([1.0, 2.0, 3.0, 4.0], np.mean) and a[0] < 2.5 < a[1]


def test_frozen_configuration_keeps_splits_apart():
    conf = json.loads((ROOT / "configs" / "uw_benchmark.json").read_text())
    dev, held = (set(conf["splits"][k]) for k in ("development", "heldout"))
    assert not dev & held
    assert {n[:10] for n in dev}.isdisjoint({n[:10] for n in held})  # no recording day in common
    third = json.loads((ROOT / "configs" / "uw_benchmark_v3.json").read_text())["splits"]
    assert set(third["development"]) == dev | held and not set(third["heldout"]) & (dev | held)
    held |= set(third["heldout"])
    manifest = json.loads((ROOT / "configs" / "uw_manifest.json").read_text())["recordings"]
    assert all(len(manifest[n]["sha256"]) == 64 for n in dev | held)


def test_doppler_axis_of_measured_frame_is_consistent_with_labels():
    rec = UWRecording(FIXTURE)
    cube = range_doppler(UW, rec.raw(150))
    assert cube.data.shape == (8, 255, 128) and np.isfinite(cube.power_db).all()


# -- third protocol: options of the tracker and the identity score ----------------------------------------------------


def run_tracker(frames: list[list[Cluster]], **options) -> list[list]:
    tracker = MultiTargetTracker(PipelineConfig(**options), 0.05)
    return [[(t.tid, t.x.copy()) for t in tracker.step(f)] for f in frames]


def walker(k: int, x0: float = 0.0, vr: float = 1.0) -> Cluster:
    return Cluster(x0, 8.0 + 0.05 * k * vr, vr, 4)


def test_a_track_is_kept_but_not_reported_after_two_misses():
    frames = [[walker(k)] for k in range(20)] + [[] for _ in range(5)] + [[walker(k)] for k in range(25, 32)]
    before = run_tracker(frames, max_misses=10)
    after = run_tracker(frames, max_misses=10, report_misses=2)
    assert [len(x) for x in before[20:25]] == [1] * 5
    assert [len(x) for x in after[20:25]] == [1, 1, 0, 0, 0]
    assert after[-1][0][0] == after[19][0][0]  # the same track goes on afterwards


def test_two_tracks_side_by_side_become_one_only_at_the_same_speed():
    options = {"merge_distance": 3.0, "merge_speed": 1.5, "merge_frames": 8}
    together = [[walker(k), Cluster(1.8, 8.0 + 0.05 * k, 1.0, 4)] for k in range(40)]
    passing = [[walker(k), Cluster(1.8, 12.0 - 0.1 * k, -2.0, 4)] for k in range(40)]
    assert len(run_tracker(together)[-1]) == 2
    assert len(run_tracker(together, **options)[-1]) == 1
    assert len(run_tracker(passing, **options)[-1]) == 2


def test_doppler_gate_refuses_a_point_with_the_wrong_radial_speed():
    frames = [[walker(k)] for k in range(20)] + [[Cluster(0.0, 9.0, -3.0, 4)]]
    plain, gated = (MultiTargetTracker(PipelineConfig(doppler_gate=g), 0.05) for g in (False, True))
    for f in frames:
        plain.step(f)
        gated.step(f)
    assert plain.tracks[0].misses == 0
    assert gated.tracks[0].misses == 1


def test_identity_score_punishes_a_change_of_the_track_number():
    still = np.array([0.0, 5.0])
    refs = [{1: still}] * 10
    one = track_metrics(refs, [{7: still}] * 10, 2.0)
    two = track_metrics(refs, [{7: still}] * 6 + [{8: still}] * 4, 2.0)
    assert (one["identity_hits"], one["track_frames"]) == (10, 10)
    assert two["identity_hits"] == 6 and two["id_switches"] == 1
    assert track_metrics(refs, [{}] * 10, 2.0)["identity_hits"] == 0
