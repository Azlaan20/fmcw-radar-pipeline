"""Phase calibration of the virtual array from targets of opportunity.

Model for one strong point target:  s_v = g * c_v * exp(j pi v u) * exp(j 4 pi vel tx_v Tc / lambda)
with u = sin(azimuth), a common complex gain g and a fixed channel phase c_v (board and cable delays).

The channel phases and the directions are estimated in turn. No reference position is needed, but one ambiguity
remains: a phase slope over the array is the same as a rotation of the whole scene. It is fixed by asking for
zero mean slope of c_v; a remaining boresight rotation has to come from a reference (see ``boresight``).
"""
from __future__ import annotations

import numpy as np

from .config import RadarConfig
from .processing import tdm_doppler_compensation


def _remove_slope(cfg: RadarConfig, phase: np.ndarray) -> np.ndarray:
    v = np.arange(cfg.n_virtual) - (cfg.n_virtual - 1) / 2
    phase = phase - phase.mean()
    return phase - v * (v @ phase) / (v @ v)


def estimate_channel_phases(cfg: RadarConfig, snapshots: np.ndarray, velocities: np.ndarray,
                            iterations: int = 30, n_grid: int = 721) -> np.ndarray:
    """Channel phases [rad] of the virtual array, shape (V,), from snapshots of shape (K, V)."""
    s = np.asarray(snapshots, complex)
    if s.ndim != 2 or s.shape[1] != cfg.n_virtual:
        raise ValueError(f"snapshots must have shape (K, {cfg.n_virtual})")
    s = np.stack([tdm_doppler_compensation(cfg, a, v) for a, v in zip(s, velocities)])
    s = s / np.maximum(np.linalg.norm(s, axis=1, keepdims=True), 1e-30)
    v = np.arange(cfg.n_virtual)
    steer = np.exp(1j * np.pi * np.outer(np.linspace(-1, 1, n_grid), v))
    phase = np.zeros(cfg.n_virtual)
    for _ in range(iterations):
        corr = (s * np.exp(-1j * phase)) @ steer.conj().T              # (K, grid)
        best = np.abs(corr).argmax(axis=1)
        gain = corr[np.arange(len(s)), best]
        resid = (s * steer[best].conj() * np.exp(-1j * np.angle(gain))[:, None]).sum(axis=0)
        # unwrap around the current estimate, then remove the part that is only a rotation
        new = phase + np.angle(resid * np.exp(-1j * phase))
        new = _remove_slope(cfg, new)
        if np.max(np.abs(new - phase)) < 1e-6:
            return new
        phase = new
    return phase


def boresight_slope(cfg: RadarConfig, phases: np.ndarray, sin_offset: float) -> np.ndarray:
    """Add the phase slope that rotates every estimate by ``-sin_offset`` (in sine space)."""
    return np.asarray(phases) + np.pi * sin_offset * (np.arange(cfg.n_virtual) - (cfg.n_virtual - 1) / 2)


def apply_calibration(data: np.ndarray, phases: np.ndarray) -> np.ndarray:
    """Remove the channel phases from data whose first axis is the virtual channel."""
    phases = np.asarray(phases, float)
    if phases.shape != (data.shape[0],):
        raise ValueError(f"expected {data.shape[0]} channel phases, got {phases.shape}")
    return data * np.exp(-1j * phases).reshape(-1, *[1] * (data.ndim - 1))
