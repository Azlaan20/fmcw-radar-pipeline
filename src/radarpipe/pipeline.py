"""End-to-end processing: raw cube -> detections -> point cloud -> clusters -> tracks."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .calibration import apply_calibration
from .cfar import ca_cfar, local_peaks, os_cfar_at
from .config import PipelineConfig, RadarConfig
from .processing import Background, RadarCube, estimate_azimuth, range_doppler
from .tracking import Cluster, MultiTargetTracker, Track, cluster_points


@dataclass
class FrameResult:
    cube: RadarCube
    detections: np.ndarray  # (N, 2) indices [doppler_bin, range_bin]
    points: np.ndarray  # (N, 4) [x, y, v_radial, snr_db]
    clusters: list[Cluster]
    tracks: list[Track]


def detect(cfg: RadarConfig, pcfg: PipelineConfig, cube: RadarCube) -> np.ndarray:
    power = 10 ** (cube.power_db / 10)
    if pcfg.cfar_kind == "os":  # local peaks first: the same detections as thresholding the whole map, but faster
        mask = local_peaks(power, np.ones(power.shape, bool))
    else:
        mask = local_peaks(power, ca_cfar(power, pcfg.cfar_guard, pcfg.cfar_train, pcfg.pfa, pcfg.cfar_looks))
    mask[:, cfg.range_axis < pcfg.min_range_m] = False
    mask[:, int(0.95 * cfg.n_samples) :] = False  # anti-alias filter roll-off region
    cells = np.argwhere(mask)
    if pcfg.cfar_kind == "os":
        cells = cells[
            os_cfar_at(power, cells, pcfg.cfar_guard, pcfg.cfar_train, pcfg.pfa, pcfg.os_rank, pcfg.cfar_looks)
        ]
    return cells


def to_points(cfg: RadarConfig, cube: RadarCube, det: np.ndarray, compensate_tdm: bool = True) -> np.ndarray:
    pts = []
    for d, r in det:
        rng = cfg.range_axis[r]
        vel = cfg.velocity_axis[d]
        az = estimate_azimuth(cfg, cube.data[:, d, r], vel if compensate_tdm else None)
        pts.append([rng * np.sin(az), rng * np.cos(az), vel, cube.power_db[d, r]])
    return np.array(pts).reshape(-1, 4)


class RadarPipeline:
    def __init__(
        self,
        cfg: RadarConfig,
        pcfg: PipelineConfig,
        frame_period: float,
        remove_static: bool = True,
        channel_phases: np.ndarray | None = None,
    ):
        self.cfg, self.pcfg = cfg, pcfg
        self.remove_static = remove_static
        self.channel_phases = channel_phases
        self.frame_period = frame_period
        self.background = Background(pcfg.background_time) if remove_static and pcfg.background_time else None
        self.tracker = MultiTargetTracker(pcfg, frame_period)

    def process(self, raw: np.ndarray, dt: float | None = None) -> FrameResult:
        """Process one frame. ``dt`` is the time since the previous frame, if it differs from the frame period."""
        expected = (self.cfg.n_virtual, self.cfg.n_chirps, self.cfg.n_samples)
        if raw.shape != expected:
            raise ValueError(f"raw cube has shape {raw.shape}, expected {expected}")
        if self.background:
            raw = self.background.remove(raw, dt or self.frame_period)
        frame_mean = self.remove_static and self.background is None
        cube = range_doppler(self.cfg, raw, frame_mean, self.pcfg.single_precision)
        if self.channel_phases is not None:
            cube.data = apply_calibration(cube.data, self.channel_phases)
        det = detect(self.cfg, self.pcfg, cube)
        pts = to_points(self.cfg, cube, det)
        clusters = cluster_points(self.moving(pts)[:, :3], self.pcfg)
        tracks = self.tracker.step(clusters, dt)
        return FrameResult(cube, det, pts, clusters, tracks)

    def moving(self, pts: np.ndarray) -> np.ndarray:
        """Points that go into clustering: all of them, or only those faster than the threshold."""
        limit = self.pcfg.moving_threshold
        if limit is None and self.remove_static and self.background is None:
            limit = 0.5 * self.cfg.velocity_resolution
        return pts if limit is None else pts[np.abs(pts[:, 2]) > limit]
