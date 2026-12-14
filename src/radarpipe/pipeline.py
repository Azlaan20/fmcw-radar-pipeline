"""End-to-end processing: raw cube -> detections -> point cloud -> clusters -> tracks."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .cfar import ca_cfar, local_peaks, os_cfar
from .config import PipelineConfig, RadarConfig
from .processing import RadarCube, estimate_azimuth, range_doppler
from .tracking import Cluster, MultiTargetTracker, Track, cluster_points


@dataclass
class FrameResult:
    cube: RadarCube
    detections: np.ndarray          # (N, 2) indices [doppler_bin, range_bin]
    points: np.ndarray              # (N, 4) [x, y, v_radial, snr_db]
    clusters: list[Cluster]
    tracks: list[Track]


def detect(cfg: RadarConfig, pcfg: PipelineConfig, cube: RadarCube) -> np.ndarray:
    power = 10 ** (cube.power_db / 10)
    if pcfg.cfar_kind == "os":
        mask = os_cfar(power, pcfg.cfar_guard, pcfg.cfar_train, pcfg.pfa, pcfg.os_rank)
    else:
        mask = ca_cfar(power, pcfg.cfar_guard, pcfg.cfar_train, pcfg.pfa)
    mask = local_peaks(power, mask)
    mask[:, cfg.range_axis < pcfg.min_range_m] = False
    mask[:, int(0.95 * cfg.n_samples):] = False       # anti-alias filter roll-off region
    return np.argwhere(mask)


def to_points(cfg: RadarConfig, cube: RadarCube, det: np.ndarray, compensate_tdm: bool = True) -> np.ndarray:
    pts = []
    for d, r in det:
        rng = cfg.range_axis[r]
        vel = cfg.velocity_axis[d]
        az = estimate_azimuth(cfg, cube.data[:, d, r], vel if compensate_tdm else None)
        pts.append([rng * np.sin(az), rng * np.cos(az), vel, cube.power_db[d, r]])
    return np.array(pts).reshape(-1, 4)


class RadarPipeline:
    def __init__(self, cfg: RadarConfig, pcfg: PipelineConfig, frame_period: float,
                 remove_static: bool = True):
        self.cfg, self.pcfg = cfg, pcfg
        self.remove_static = remove_static
        self.tracker = MultiTargetTracker(pcfg, frame_period)

    def process(self, raw: np.ndarray) -> FrameResult:
        cube = range_doppler(self.cfg, raw, remove_static=self.remove_static)
        det = detect(self.cfg, self.pcfg, cube)
        pts = to_points(self.cfg, cube, det)
        moving = pts[np.abs(pts[:, 2]) > 0.5 * self.cfg.velocity_resolution] if self.remove_static else pts
        clusters = cluster_points(moving[:, :3], self.pcfg)
        tracks = self.tracker.step(clusters)
        return FrameResult(cube, det, pts, clusters, tracks)
