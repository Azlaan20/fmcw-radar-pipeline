"""Range / Doppler / angle processing of the raw IF cube."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.fft import fft

from .config import RadarConfig


@dataclass
class RadarCube:
    """Complex range-Doppler data per virtual channel, shape (V, D, R)."""

    data: np.ndarray
    power_db: np.ndarray  # non-coherently integrated RD map, shape (D, R)


def range_doppler(
    cfg: RadarConfig, raw: np.ndarray, remove_static: bool = False, single_precision: bool = False
) -> RadarCube:
    """2-D FFT with Hann windows; Doppler axis is fft-shifted (zero velocity in the middle).

    ``single_precision`` computes with 32-bit floats, which is faster. The rounding error lies far below receiver noise.
    """
    x = raw.astype(np.complex64) if single_precision else raw
    if remove_static:
        # simple MTI: subtract the mean over slow time per range bin
        x = x - x.mean(axis=1, keepdims=True)
    w_r = np.hanning(cfg.n_samples)
    w_d = np.hanning(cfg.n_chirps)
    # normalise window gain so that noise floor stays near 0 dB
    window = w_d[:, None] * w_r / np.sqrt(np.sum(w_r**2) * np.sum(w_d**2))
    if single_precision:
        window = window.astype(np.float32)
    rd = np.fft.fftshift(fft(fft(x * window, axis=2, overwrite_x=True), axis=1, overwrite_x=True), axes=1)
    power = np.mean(rd.real**2 + rd.imag**2, axis=0)
    return RadarCube(rd, 10 * np.log10(power + 1e-12))


class Background:
    """Static background per channel and ADC sample, averaged over many frames.

    A phase change of half a turn needs only a quarter wavelength of movement (1 mm at 77 GHz). An object that creeps at
    a few cm/s therefore cancels in an average over seconds, while walls and parked cars stay. Subtracting this average
    keeps the slow object. The price: an object that really stands still is absorbed like a wall.
    """

    def __init__(self, time_constant: float):
        if not time_constant > 0:
            raise ValueError("the averaging time must be positive")
        self.time_constant = time_constant
        self.mean: np.ndarray | None = None
        self.age = 0.0

    def remove(self, raw: np.ndarray, dt: float) -> np.ndarray:
        now = raw.mean(axis=1, keepdims=True)
        # a plain mean at first, an exponential one after the averaging time
        self.age += dt
        weight = 1.0 if self.mean is None else max(dt / self.age, 1 - np.exp(-dt / self.time_constant))
        self.mean = now if self.mean is None else self.mean + weight * (now - self.mean)
        return raw - self.mean


def tdm_doppler_compensation(cfg: RadarConfig, snapshot: np.ndarray, velocity: float) -> np.ndarray:
    """Remove the Doppler-induced phase each TX collects from its slot in the TDM cycle.

    Without this, a moving target shows up at a wrong azimuth because the
    phase difference between TX0 and TX1 virtual elements is partly Doppler.
    """
    tx = np.repeat(np.arange(cfg.n_tx), cfg.n_rx)
    corr = np.exp(-1j * 4 * np.pi * velocity * tx * cfg.chirp_period / cfg.wavelength)
    return snapshot * corr


def estimate_azimuth(
    cfg: RadarConfig, snapshot: np.ndarray, velocity: float | None = None, refine: bool = True
) -> float:
    """Azimuth [rad] from one virtual-array snapshot via a zero-padded FFT.

    The FFT peak is refined with parabolic interpolation on the magnitude.
    """
    if velocity is not None:
        snapshot = tdm_doppler_compensation(cfg, snapshot, velocity)
    n = cfg.n_angle_fft
    win = np.hanning(cfg.n_virtual + 2)[1:-1]
    spec = np.abs(np.fft.fftshift(np.fft.fft(snapshot * win, n)))
    k = int(np.argmax(spec))
    delta = 0.0
    if refine and 0 < k < n - 1:
        a, b, c = spec[k - 1], spec[k], spec[k + 1]
        den = a - 2 * b + c
        if den != 0:
            delta = 0.5 * (a - c) / den
    u = (k + delta - n // 2) * 2.0 / n
    return float(np.arcsin(np.clip(u, -1.0, 1.0)))
