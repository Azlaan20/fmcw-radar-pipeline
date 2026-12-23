"""Point clustering and a constant-velocity multi-target tracker.

Tracker: extended Kalman filter per track (state [x, y, vx, vy]) that fuses the
cluster position with the measured radial (Doppler) velocity, global nearest
neighbour association with Mahalanobis gating on position (Hungarian
algorithm), M-of-N confirmation and miss-based deletion.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import count

import numpy as np
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import DBSCAN

from .config import PipelineConfig


@dataclass
class Cluster:
    x: float
    y: float
    vr: float
    n_points: int


def cluster_points(points: np.ndarray, cfg: PipelineConfig) -> list[Cluster]:
    """points: (N, 3) array of [x, y, v_radial]. Returns one cluster per object."""
    if len(points) == 0:
        return []
    feats = points.copy()
    feats[:, 2] *= cfg.velocity_weight
    labels = DBSCAN(eps=cfg.dbscan_eps, min_samples=cfg.dbscan_min_samples).fit_predict(feats)
    out = []
    for lab in sorted(set(labels) - {-1}):
        p = points[labels == lab]
        out.append(Cluster(float(p[:, 0].mean()), float(p[:, 1].mean()), float(np.median(p[:, 2])), len(p)))
    return out


_ids = count()


@dataclass
class Track:
    x: np.ndarray  # [x, y, vx, vy]
    P: np.ndarray
    tid: int = field(default_factory=lambda: next(_ids))
    hits: list = field(default_factory=list)  # recent hit/miss history (bool)
    misses: int = 0
    confirmed: bool = False
    age: int = 0
    held: float | None = None  # [s] since the object stopped, None while it is detected
    last_hit: np.ndarray | None = None  # state after the last detection
    close: dict = field(default_factory=dict)  # older track id -> frames spent side by side


class MultiTargetTracker:
    H = np.array([[1.0, 0, 0, 0], [0, 1.0, 0, 0]])

    def __init__(self, cfg: PipelineConfig, dt: float):
        self.cfg = cfg
        self.dt = dt
        self.tracks: list[Track] = []
        self._set_motion(dt)
        self.R = np.diag(np.square(cfg.meas_noise))

    # -- helpers -------------------------------------------------------------
    def _set_motion(self, dt: float):
        """Constant-velocity model with discrete white-noise acceleration for a step of ``dt`` seconds."""
        q = self.cfg.process_noise
        self.F = np.array([[1, 0, dt, 0], [0, 1, 0, dt], [0, 0, 1, 0], [0, 0, 0, 1]], float)
        g = np.array([[dt**3 / 3, dt**2 / 2], [dt**2 / 2, dt]])
        self.Q = q * np.block([[g[0, 0] * np.eye(2), g[0, 1] * np.eye(2)], [g[1, 0] * np.eye(2), g[1, 1] * np.eye(2)]])

    def _predict(self):
        for t in self.tracks:
            if t.held is not None:  # stands still: position and uncertainty stay
                t.held += self.F[0, 2]
                t.age += 1
                continue
            t.x = self.F @ t.x
            t.P = self.F @ t.P @ self.F.T + self.Q
            t.age += 1

    def _innovation(self, t: Track, z: np.ndarray):
        """Position-only innovation, used for gating and association."""
        S = self.H @ t.P @ self.H.T + self.R
        y = z - self.H @ t.x
        return y, S

    def _doppler_innovation(self, t: Track, c: Cluster):
        """Innovation, its covariance, Jacobian and noise for z = [x, y, v_r], v_r = (x*vx + y*vy) / r."""
        px, py, vx, vy = t.x
        r = max(np.hypot(px, py), 1e-3)
        vr = (px * vx + py * vy) / r
        Hj = np.array(
            [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [(vx * r - px * vr) / r**2, (vy * r - py * vr) / r**2, px / r, py / r],
            ]
        )
        R = np.diag([*np.square(self.cfg.meas_noise), self.cfg.vr_noise**2])
        y = np.array([c.x - px, c.y - py, c.vr - vr])
        span = self.cfg.velocity_ambiguity
        if span:
            y[2] = (y[2] + span / 2) % span - span / 2  # Doppler is only known modulo the unambiguous span
        return y, Hj @ t.P @ Hj.T + R, Hj, R

    def _update(self, t: Track, c: Cluster):
        """EKF update with position and radial velocity."""
        y, S, Hj, R = self._doppler_innovation(t, c)
        K = t.P @ Hj.T @ np.linalg.inv(S)
        t.x = t.x + K @ y
        I_KH = np.eye(4) - K @ Hj
        t.P = I_KH @ t.P @ I_KH.T + K @ R @ K.T  # Joseph form

    def _new_track(self, c: Cluster) -> Track:
        # initialise the velocity along the line of sight from the radial speed
        r = np.hypot(c.x, c.y)
        u = np.array([c.x, c.y]) / max(r, 1e-6)
        v0 = c.vr * u
        P = np.diag([0.5, 0.5, 9.0, 9.0])
        return Track(np.array([c.x, c.y, v0[0], v0[1]]), P)

    def _merge(self):
        """Drop the younger of two confirmed tracks that stay side by side: one large object gave two clusters."""
        drop, ok = set(), [t for t in self.tracks if t.confirmed]
        for i, old in enumerate(ok):
            for new in ok[i + 1 :]:  # self.tracks is in order of birth
                d = old.x - new.x
                if np.hypot(*d[:2]) < self.cfg.merge_distance and np.hypot(*d[2:]) < self.cfg.merge_speed:
                    new.close[old.tid] = new.close.get(old.tid, 0) + 1
                    if new.close[old.tid] >= self.cfg.merge_frames:
                        drop.add(new.tid)
                else:
                    new.close.pop(old.tid, None)
        self.tracks = [t for t in self.tracks if t.tid not in drop]

    def _hold(self, t: Track, hit: bool):
        """Keep a slow confirmed track in place once it is no longer detected. The next detection releases it."""
        if hit:
            t.held, t.last_hit = None, t.x.copy()
        elif (
            t.held is None
            and t.confirmed
            and t.last_hit is not None
            and t.misses > (self.cfg.report_misses or 0)
            and np.hypot(*t.last_hit[2:]) < self.cfg.hold_speed
        ):
            t.held = 0.0
            t.x = np.array([*t.last_hit[:2], 0.0, 0.0])
            t.P = np.diag([0.25, 0.25, 1.0, 1.0])

    def _alive(self, t: Track) -> bool:
        if t.held is not None and self.cfg.hold_time is not None:
            return t.held <= self.cfg.hold_time
        return t.misses <= self.cfg.max_misses and (t.confirmed or t.misses <= 1)

    # -- main step -----------------------------------------------------------
    def step(self, clusters: list[Cluster], dt: float | None = None) -> list[Track]:
        """Advance by ``dt`` seconds (default: the frame period) and process the clusters of the new frame."""
        dt = self.dt if dt is None else dt
        if not (np.isfinite(dt) and dt > 0):
            raise ValueError(f"time step must be positive, got {dt}")
        self._set_motion(dt)
        self._predict()
        Z = np.array([[c.x, c.y] for c in clusters]).reshape(-1, 2)
        n_t, n_z = len(self.tracks), len(Z)
        assigned_t, assigned_z = set(), set()

        if n_t and n_z:
            cost = np.full((n_t, n_z), 1e6)
            for i, t in enumerate(self.tracks):
                for j in range(n_z):
                    if self.cfg.doppler_gate:
                        y, S = self._doppler_innovation(t, clusters[j])[:2]
                    else:
                        y, S = self._innovation(t, Z[j])
                    d2 = float(y @ np.linalg.solve(S, y))
                    if d2 < self.cfg.gate_chi2:
                        cost[i, j] = d2 + np.log(np.linalg.det(S))
            rows, cols = linear_sum_assignment(cost)
            for i, j in zip(rows, cols):
                if cost[i, j] >= 1e6:
                    continue
                t = self.tracks[i]
                if self.cfg.use_doppler:
                    self._update(t, clusters[j])
                else:
                    y, S = self._innovation(t, Z[j])
                    K = t.P @ self.H.T @ np.linalg.inv(S)
                    t.x = t.x + K @ y
                    I_KH = np.eye(4) - K @ self.H
                    t.P = I_KH @ t.P @ I_KH.T + K @ self.R @ K.T
                assigned_t.add(i)
                assigned_z.add(j)

        for i, t in enumerate(self.tracks):
            hit = i in assigned_t
            t.hits = (t.hits + [hit])[-self.cfg.confirm_n :]
            t.misses = 0 if hit else t.misses + 1
            if not t.confirmed and sum(t.hits) >= self.cfg.confirm_m:
                t.confirmed = True
            if self.cfg.hold_time is not None:
                self._hold(t, hit)

        self.tracks = [t for t in self.tracks if self._alive(t)]
        for j in range(n_z):
            if j not in assigned_z:
                nt = self._new_track(clusters[j])
                nt.hits = [True]
                self.tracks.append(nt)
        if self.cfg.merge_distance:
            self._merge()
        limit = self.cfg.report_misses
        return [t for t in self.tracks if t.confirmed and (limit is None or t.misses <= limit or t.held is not None)]
