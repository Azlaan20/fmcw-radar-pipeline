"""2-D CFAR detectors on a range-Doppler power map (linear power in, mask out)."""
from __future__ import annotations

import numpy as np
from scipy.ndimage import maximum_filter, uniform_filter
from scipy.optimize import brentq


def _ring_kernel(guard: tuple, train: tuple) -> np.ndarray:
    gr, gd = guard
    tr, td = train
    h_r, h_d = gr + tr, gd + td
    k = np.ones((2 * h_d + 1, 2 * h_r + 1), dtype=bool)
    k[td:td + 2 * gd + 1, tr:tr + 2 * gr + 1] = False
    return k


def ca_alpha(n_train: int, pfa: float) -> float:
    """Threshold factor of cell-averaging CFAR for square-law detected noise."""
    return n_train * (pfa ** (-1.0 / n_train) - 1.0)


def ca_cfar(power: np.ndarray, guard=(2, 2), train=(8, 4), pfa=1e-5) -> np.ndarray:
    """Cell-averaging CFAR, implemented with box filters so it runs in O(N).

    Axis 0 is Doppler (wraps around), axis 1 is range (edges reflected).
    """
    kernel = _ring_kernel(guard, train)
    n_train = int(kernel.sum())
    size_outer = kernel.shape
    size_inner = (2 * guard[1] + 1, 2 * guard[0] + 1)
    mode = ("wrap", "reflect")
    s_outer = uniform_filter(power, size=size_outer, mode=mode) * np.prod(size_outer)
    s_inner = uniform_filter(power, size=size_inner, mode=mode) * np.prod(size_inner)
    noise = (s_outer - s_inner) / n_train
    return power > ca_alpha(n_train, pfa) * noise


def os_alpha(n_train: int, rank: int, pfa: float) -> float:
    """Solve the OS-CFAR threshold factor for a given Pfa (Rohling 1983).

    Pfa = prod_{i=0}^{k-1} (N - i) / (N - i + alpha)
    """
    def f(alpha):
        i = np.arange(rank)
        return np.sum(np.log((n_train - i) / (n_train - i + alpha))) - np.log(pfa)
    return brentq(f, 1e-6, 1e6)


def os_cfar(power: np.ndarray, guard=(2, 2), train=(8, 4), pfa=1e-5, rank_frac=0.75) -> np.ndarray:
    """Ordered-statistic CFAR. More robust than CA next to other targets, but slower.

    Uses a sliding window view; fine for map sizes up to a few 100k cells.
    """
    kernel = _ring_kernel(guard, train)
    n_train = int(kernel.sum())
    rank = max(1, round(rank_frac * n_train))
    alpha = os_alpha(n_train, rank, pfa)
    hd, hr = kernel.shape[0] // 2, kernel.shape[1] // 2
    padded = np.pad(power, ((hd, hd), (0, 0)), mode="wrap")
    padded = np.pad(padded, ((0, 0), (hr, hr)), mode="reflect")
    win = np.lib.stride_tricks.sliding_window_view(padded, kernel.shape)   # (D, R, kd, kr)
    cells = win[..., kernel]                                                # (D, R, n_train)
    kth = np.partition(cells, rank - 1, axis=-1)[..., rank - 1]
    return power > alpha * kth


def local_peaks(power: np.ndarray, mask: np.ndarray, size=(3, 3)) -> np.ndarray:
    """Keep only CFAR hits that are local maxima, removing smeared neighbours."""
    peaks = power == maximum_filter(power, size=size, mode=("wrap", "nearest"))
    return mask & peaks


def theoretical_pd_ca(snr_linear: np.ndarray, n_train: int, pfa: float) -> np.ndarray:
    """Closed-form Pd of CA-CFAR for a Swerling-1 target in exponential noise:
    Pd = (1 + alpha / (N (1 + SNR)))^-N  (single look, square-law detector)."""
    alpha = ca_alpha(n_train, pfa)
    return (1.0 + alpha / (n_train * (1.0 + snr_linear))) ** (-n_train)


def theoretical_pfa_os(n_train: int, rank: int, alpha: float) -> float:
    i = np.arange(rank)
    return float(np.prod((n_train - i) / (n_train - i + alpha)))
