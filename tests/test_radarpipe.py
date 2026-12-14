import numpy as np
import pytest

from radarpipe import PipelineConfig, RadarConfig, Target, synthesize_frame
from radarpipe.cfar import ca_cfar, os_alpha, os_cfar, theoretical_pfa_os
from radarpipe.metrics import match_detections, ospa
from radarpipe.processing import estimate_azimuth, range_doppler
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
    p[32, 30] = 1e4           # strong interferer inside the training window
    p[32, 36] = 60.0          # weak target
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
