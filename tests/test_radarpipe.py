import numpy as np
import pytest

from radarpipe import PipelineConfig, RadarConfig, RadarPipeline, Target, synthesize_frame
from radarpipe.cfar import ca_cfar, os_alpha, os_cfar, os_cfar_at, theoretical_pfa_os
from radarpipe.metrics import match_detections, ospa
from radarpipe.processing import Background, estimate_azimuth, range_doppler
from radarpipe.tracking import Cluster, MultiTargetTracker

CFG = RadarConfig()


def test_derived_parameters():
    s = CFG.summary()
    assert s["range_resolution_m"] == pytest.approx(0.195, abs=1e-3)
    assert s["max_range_m"] == pytest.approx(50.0, abs=0.1)
    assert CFG.velocity_axis[CFG.n_chirps // 2] == 0.0
    assert CFG.n_virtual == 8


@pytest.mark.parametrize("r, v, az_deg", [(12.0, 3.0, -25.0), (30.0, -6.0, 10.0), (42.0, 8.5, 35.0)])
def test_single_target_is_located(r, v, az_deg):
    rng = np.random.default_rng(0)
    az = np.deg2rad(az_deg)
    tgt = Target(r * np.sin(az), r * np.cos(az), v * np.sin(az), v * np.cos(az), rcs=10.0)
    cube = range_doppler(CFG, synthesize_frame(CFG, [tgt], rng))
    d, rb = np.unravel_index(np.argmax(cube.power_db), cube.power_db.shape)
    assert abs(CFG.range_axis[rb] - r) <= CFG.range_resolution
    assert abs(CFG.velocity_axis[d] - v) <= CFG.velocity_resolution
    az_hat = estimate_azimuth(CFG, cube.data[:, d, rb], CFG.velocity_axis[d])
    assert abs(np.rad2deg(az_hat) - az_deg) < 1.5


def test_tdm_compensation_removes_angle_bias():
    rng = np.random.default_rng(1)
    az = np.deg2rad(20.0)
    tgt = Target(20 * np.sin(az), 20 * np.cos(az), 10 * np.sin(az), 10 * np.cos(az), rcs=10.0)
    cube = range_doppler(CFG, synthesize_frame(CFG, [tgt], rng))
    d, rb = np.unravel_index(np.argmax(cube.power_db), cube.power_db.shape)
    snap, v = cube.data[:, d, rb], CFG.velocity_axis[d]
    err_raw = abs(np.rad2deg(estimate_azimuth(CFG, snap)) - 20)
    err_comp = abs(np.rad2deg(estimate_azimuth(CFG, snap, v)) - 20)
    assert err_raw > 4.0 and err_comp < 0.5


@pytest.mark.parametrize("detector", [ca_cfar, os_cfar])
def test_cfar_false_alarm_rate(detector):
    rng = np.random.default_rng(2)
    pfa = 1e-3
    hits = sum(detector(rng.exponential(1.0, (128, 128)), pfa=pfa).sum() for _ in range(10))
    measured = hits / (10 * 128 * 128)
    assert 0.5 * pfa < measured < 2.0 * pfa


def test_os_alpha_solves_pfa_equation():
    a = os_alpha(140, 105, 1e-5)
    assert theoretical_pfa_os(140, 105, a) == pytest.approx(1e-5, rel=1e-6)


def test_os_cfar_beats_ca_next_to_strong_target():
    p = np.ones((64, 64))
    p[32, 30] = 1e4  # strong interferer inside the training window
    p[32, 36] = 60.0  # weak target
    assert not ca_cfar(p, pfa=1e-4)[32, 36]
    assert os_cfar(p, pfa=1e-4)[32, 36]


def test_ospa_properties():
    X = np.array([[0.0, 0.0], [5.0, 5.0]])
    assert ospa(X, X) == 0.0
    assert ospa(X, np.empty((0, 2)), c=5.0) == 5.0
    assert ospa(X, X[:1], c=5.0) == pytest.approx(np.sqrt(25 / 2))
    assert match_detections(X, X + 0.1) == (2, 0, 0)


def test_tracker_converges_on_straight_line():
    pcfg = PipelineConfig()
    trk = MultiTargetTracker(pcfg, dt=0.05)
    rng = np.random.default_rng(3)
    x, y, vx, vy = 0.0, 10.0, 3.0, 1.0
    for _ in range(60):
        x, y = x + vx * 0.05, y + vy * 0.05
        vr = (x * vx + y * vy) / np.hypot(x, y)
        tracks = trk.step([Cluster(x + rng.normal(0, 0.3), y + rng.normal(0, 0.3), vr + rng.normal(0, 0.3), 4)])
    assert len(tracks) == 1
    est = tracks[0].x
    assert np.hypot(est[0] - x, est[1] - y) < 0.6
    assert np.hypot(est[2] - vx, est[3] - vy) < 0.8


def test_fast_os_cfar_takes_the_same_decisions_as_the_full_map():
    rng = np.random.default_rng(5)
    p = rng.gamma(8, 1 / 8, (96, 80))
    for _ in range(25):
        p[rng.integers(96), rng.integers(80)] *= 10 ** rng.uniform(0.3, 3)
    cells = np.argwhere(np.ones(p.shape, bool))  # every cell, also at the edges
    for pfa in (1e-2, 1e-5):
        for rank in (0.5, 0.75, 1.0):
            full = os_cfar(p, pfa=pfa, looks=8, rank_frac=rank)
            assert full.any()
            assert np.array_equal(os_cfar_at(p, cells, pfa=pfa, looks=8, rank_frac=rank), full.ravel())
    assert len(os_cfar_at(p, cells[:0])) == 0


def test_single_precision_changes_nothing_that_matters():
    raw = synthesize_frame(CFG, [Target(3.0, 20.0, 0.0, 4.0, rcs=5.0)], np.random.default_rng(6))
    a, b = (range_doppler(CFG, raw, True, single) for single in (False, True))
    assert b.data.dtype == np.complex64
    assert np.abs(a.power_db - b.power_db)[a.power_db > -5].max() < 0.01


class _Still:
    def uniform(self, *_):
        return 0.0

    def standard_normal(self, shape):
        return np.zeros(shape)


def _walk_and_stop(**settings):
    """Share of frames with a track on a person who stops after 2 s, during the 3 s that follow."""
    rng = np.random.default_rng(7)
    wall = synthesize_frame(CFG, [Target(-5.0, 15.0, rcs=5.0), Target(4.0, 25.0, rcs=5.0)], _Still(), coherent=True)
    pcfg = PipelineConfig(cfar_kind="os", pfa=1e-9, cfar_looks=8, dbscan_eps=1.0, dbscan_min_samples=1, **settings)
    chain, t, hits = RadarPipeline(CFG, pcfg, 0.1), Target(1.0, 9.0, 0.0, 1.0, rcs=1.0), 0
    for k in range(50):
        if k == 20:
            t.vy = 0.0
        r = chain.process(wall + synthesize_frame(CFG, [t], rng, coherent=True))
        hits += k >= 20 and any(np.hypot(s.x[0] - t.x, s.x[1] - t.y) < 1 for s in r.tracks)
        t = t.step(0.1)
    return hits / 30


def test_a_person_who_stops_stays_visible_only_with_the_slow_background():
    assert _walk_and_stop(background_time=10.0) > 0.9
    assert _walk_and_stop() < 0.5


def test_background_learns_walls_and_refuses_bad_settings():
    b = Background(1.0)
    wall = np.full((2, 4, 3), 1.0 + 2.0j)
    assert np.allclose(b.remove(wall, 0.1), 0)
    moved = [np.abs(b.remove(wall * 2, 0.1)).max() for _ in range(80)]
    assert moved[0] > 1.0 and moved[-1] < 0.01  # a new wall is learned
    with pytest.raises(ValueError, match="positive"):
        Background(0.0)


def _walk_then_vanish(cfg, stop_after=60, gone=80, again=0, end_speed=0.0):
    """Someone walks away from the radar and slows down over 30 frames to end_speed. Then no detection for a while."""
    trk, y, shown = MultiTargetTracker(cfg, 0.05), 5.0, []
    for k in range(stop_after + gone + again):
        slowing = np.clip((k - stop_after + 30) / 30, 0, 1)
        v = 1.2 + (end_speed - 1.2) * slowing
        y += v * 0.05
        seen = k < stop_after or k >= stop_after + gone
        shown.append([(t.tid, *t.x[:2]) for t in trk.step([Cluster(0.0, y, v, 4)] if seen else [])])
        if stop_after <= k < stop_after + gone:
            y -= v * 0.05
    return y, shown


def test_a_held_track_stays_and_continues_with_the_same_number():
    y, off = _walk_then_vanish(PipelineConfig(), again=10)
    assert not off[120]
    y, on = _walk_then_vanish(PipelineConfig(hold_time=5.0), again=10)
    first = on[50][0][0]
    assert all(len(s) == 1 and s[0][0] == first for s in on[50:])
    assert abs(on[130][0][2] - y) < 0.3


def test_a_held_track_ends_after_its_time_and_fast_objects_are_not_held():
    _, on = _walk_then_vanish(PipelineConfig(hold_time=2.0), gone=80)
    assert on[60 + 30] and not on[-1]
    _, fast = _walk_then_vanish(PipelineConfig(hold_time=30.0), end_speed=1.2)
    assert not fast[-1]
