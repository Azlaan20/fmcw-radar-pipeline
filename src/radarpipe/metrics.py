"""Evaluation metrics: OSPA distance and simple detection statistics."""

from __future__ import annotations

import numpy as np
from scipy.optimize import linear_sum_assignment


def ospa(X: np.ndarray, Y: np.ndarray, c: float = 5.0, p: float = 2.0) -> float:
    """Optimal Sub-Pattern Assignment distance between two point sets (Schuhmacher 2008).

    X, Y: arrays of shape (m, d) and (n, d). Penalises both localisation error
    and cardinality error (missed / false tracks) with cut-off c.
    """
    X = np.asarray(X, float).reshape(-1, 2)
    Y = np.asarray(Y, float).reshape(-1, 2)
    m, n = len(X), len(Y)
    if m == 0 and n == 0:
        return 0.0
    if m == 0 or n == 0:
        return float(c)
    if m > n:
        X, Y, m, n = Y, X, n, m
    D = np.minimum(np.linalg.norm(X[:, None, :] - Y[None, :, :], axis=2), c) ** p
    r, k = linear_sum_assignment(D)
    return float(((D[r, k].sum() + (c**p) * (n - m)) / n) ** (1.0 / p))


def match_detections(truth_xy: np.ndarray, det_xy: np.ndarray, radius: float = 2.0):
    """Count true positives, misses and false alarms with a distance gate."""
    truth_xy = np.asarray(truth_xy, float).reshape(-1, 2)
    det_xy = np.asarray(det_xy, float).reshape(-1, 2)
    if len(truth_xy) == 0 or len(det_xy) == 0:
        return 0, len(truth_xy), len(det_xy)
    D = np.linalg.norm(truth_xy[:, None] - det_xy[None], axis=2)
    r, k = linear_sum_assignment(D)
    tp = int(np.sum(D[r, k] <= radius))
    return tp, len(truth_xy) - tp, len(det_xy) - tp
