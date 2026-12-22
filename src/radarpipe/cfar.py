"""2-D CFAR detectors on a range-Doppler power map (linear power in, mask out)."""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.ndimage import maximum_filter, uniform_filter
from scipy.optimize import brentq
from scipy.stats import beta as beta_dist
from scipy.stats import f as f_dist
from scipy.stats import gamma as gamma_dist


def _ring_kernel(guard: tuple, train: tuple) -> np.ndarray:
    gr, gd = guard
    tr, td = train
    h_r, h_d = gr + tr, gd + td
    k = np.ones((2 * h_d + 1, 2 * h_r + 1), dtype=bool)
    k[td : td + 2 * gd + 1, tr : tr + 2 * gr + 1] = False
    return k


def training_cells(guard: tuple = (2, 2), train: tuple = (8, 4)) -> int:
    """Number of training cells of the two-dimensional window (248 for the default window)."""
    return int(_ring_kernel(guard, train).sum())


@lru_cache(maxsize=64)
def ca_alpha(n_train: int, pfa: float, looks: int = 1) -> float:
    """Threshold factor of cell-averaging CFAR for square-law detected noise.

    ``looks`` is the number of independent channels averaged into each cell. A cell is then Gamma(looks)
    distributed, and the ratio of the cell to the training mean follows an F distribution with
    (2 looks, 2 looks n_train) degrees of freedom. looks=1 is the classic closed form.
    """
    if looks > 1:
        return float(f_dist.isf(pfa, 2 * looks, 2 * looks * n_train))
    return n_train * (pfa ** (-1.0 / n_train) - 1.0)


def ca_cfar(power: np.ndarray, guard=(2, 2), train=(8, 4), pfa=1e-5, looks=1) -> np.ndarray:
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
    return power > ca_alpha(n_train, pfa, looks) * noise


@lru_cache(maxsize=64)
def os_alpha(n_train: int, rank: int, pfa: float, looks: int = 1) -> float:
    """Solve the OS-CFAR threshold factor for a given Pfa (Rohling 1983).

    Pfa = prod_{i=0}^{k-1} (N - i) / (N - i + alpha)

    For cells averaged over ``looks`` channels there is no such product. The k-th ordered cell is then
    G^-1(U) with U ~ Beta(k, N - k + 1), and Pfa = E[1 - G(alpha G^-1(U))] is integrated numerically.
    """
    if looks > 1:
        u = beta_dist.ppf((np.arange(400) + 0.5) / 400, rank, n_train - rank + 1)
        kth = gamma_dist.ppf(u, looks)
        return brentq(lambda a: np.log(np.mean(gamma_dist.sf(a * kth, looks)) + 1e-300) - np.log(pfa), 0.1, 100.0)

    def f(alpha):
        i = np.arange(rank)
        return np.sum(np.log((n_train - i) / (n_train - i + alpha))) - np.log(pfa)

    return brentq(f, 1e-6, 1e6)


def os_cfar(power: np.ndarray, guard=(2, 2), train=(8, 4), pfa=1e-5, rank_frac=0.75, looks=1) -> np.ndarray:
    """Ordered-statistic CFAR. More robust than CA next to other targets, but slower.

    Uses a sliding window view; fine for map sizes up to a few 100k cells.
    """
    kernel = _ring_kernel(guard, train)
    n_train = int(kernel.sum())
    rank = max(1, round(rank_frac * n_train))
    alpha = os_alpha(n_train, rank, pfa, looks)
    hd, hr = kernel.shape[0] // 2, kernel.shape[1] // 2
    padded = np.pad(power, ((hd, hd), (0, 0)), mode="wrap")
    padded = np.pad(padded, ((0, 0), (hr, hr)), mode="reflect")
    win = np.lib.stride_tricks.sliding_window_view(padded, kernel.shape)  # (D, R, kd, kr)
    cells = win[..., kernel]  # (D, R, n_train)
    kth = np.partition(cells, rank - 1, axis=-1)[..., rank - 1]
    return power > alpha * kth


def _training_indices(shape: tuple, cells: np.ndarray, guard, train) -> tuple[np.ndarray, np.ndarray]:
    """Doppler (wrapped) and range (not yet reflected) indices of the training cells of every given cell."""
    kernel = _ring_kernel(guard, train)
    off_d, off_r = np.nonzero(kernel)
    d = (cells[:, :1] + off_d - kernel.shape[0] // 2) % shape[0]
    return d, cells[:, 1:] + off_r - kernel.shape[1] // 2


def _reflect(r: np.ndarray, n: int) -> np.ndarray:
    """Reflection at the edges like ``numpy.pad(mode="reflect")``: the edge cell is not repeated."""
    r = np.abs(r)
    return np.where(r >= n, 2 * n - 2 - r, r)


def os_cfar_at(
    power: np.ndarray, cells: np.ndarray, guard=(2, 2), train=(8, 4), pfa=1e-5, rank_frac=0.75, looks=1
) -> np.ndarray:
    """The decision of ``os_cfar`` for the given (doppler, range) cells only.

    A cell is above ``alpha`` times the k-th smallest training cell exactly if at least k training cells lie below
    power / alpha. Counting them needs no sorting. A detection must also be a local peak, so testing the peaks alone
    gives the same detections as testing the whole map.
    """
    kernel = _ring_kernel(guard, train)
    n_train = int(kernel.sum())
    rank = max(1, round(rank_frac * n_train))
    hd, hr = kernel.shape[0] // 2, kernel.shape[1] // 2
    padded = np.pad(np.pad(power, ((hd, hd), (0, 0)), mode="wrap"), ((0, 0), (hr, hr)), mode="reflect")
    off_d, off_r = np.nonzero(kernel)
    offsets = off_d * padded.shape[1] + off_r
    first = cells[:, 0] * padded.shape[1] + cells[:, 1]  # flat index of the window corner in the padded map
    limit = power[cells[:, 0], cells[:, 1]] / os_alpha(n_train, rank, pfa, looks)
    flat = padded.ravel()

    # Most peaks are noise and lie far below the threshold. They fail as soon as more than N - k cells of any part of
    # the window reach the limit, so a spread half of the window sorts them out without changing the decision.
    part = offsets[::2]
    maybe = np.flatnonzero(np.count_nonzero(flat[first[:, None] + part] >= limit[:, None], axis=1) <= n_train - rank)
    below = np.count_nonzero(flat[first[maybe, None] + offsets] < limit[maybe, None], axis=1)
    out = np.zeros(len(cells), bool)
    out[maybe] = below >= rank
    return out


def threshold_ratio(
    power: np.ndarray, cells: np.ndarray, kind: str, guard=(2, 2), train=(8, 4), rank_frac=0.75
) -> np.ndarray:
    """Power divided by the CFAR noise estimate at the given (doppler, range) cells.

    ``threshold_ratio(...) > alpha`` is the same decision as the full detectors above, so one pass over the
    data is enough to compare many false-alarm settings.
    """
    d, r = _training_indices(power.shape, cells, guard, train)
    if kind == "ca":  # scipy "reflect" repeats the edge cell
        r = np.where(r < 0, -r - 1, r)
        r = np.where(r >= power.shape[1], 2 * power.shape[1] - 1 - r, r)
        noise = power[d, r].mean(axis=1)
    elif kind == "os":  # numpy "reflect" does not
        rank = max(1, round(rank_frac * d.shape[1]))
        noise = np.partition(power[d, _reflect(r, power.shape[1])], rank - 1, axis=1)[:, rank - 1]
    else:
        raise ValueError(f"unknown CFAR kind: {kind}")
    return power[cells[:, 0], cells[:, 1]] / noise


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
