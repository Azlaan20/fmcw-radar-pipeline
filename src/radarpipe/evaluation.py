"""Scoring of detections and tracks against labelled objects.

Rules, fixed before the held-out evaluation (docs/PROTOCOL_UW.md):
- One object can be matched to one estimate only (minimum total distance, then a distance gate).
- An estimate without a partner is "unmatched". It is a false alarm only if every object in the scene is labelled,
  which is not the case for camera labels, so the count is an upper bound for false alarms.
- Rates are pooled over objects or frames. Uncertainty comes from resampling whole recordings.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np
from scipy.optimize import linear_sum_assignment


def match(ref_xy: np.ndarray, est_xy: np.ndarray, gate: float) -> list[tuple[int, int]]:
    """Pairs (reference index, estimate index) with distance <= gate, maximising the number of pairs first."""
    ref_xy = np.asarray(ref_xy, float).reshape(-1, 2)
    est_xy = np.asarray(est_xy, float).reshape(-1, 2)
    if not len(ref_xy) or not len(est_xy):
        return []
    dist = np.linalg.norm(ref_xy[:, None] - est_xy[None], axis=2)
    cost = np.where(dist <= gate, dist, 1e6)
    return [(int(i), int(j)) for i, j in zip(*linear_sum_assignment(cost)) if dist[i, j] <= gate]


def wrap(x, span: float):
    """Wrap a velocity difference into [-span/2, span/2)."""
    return (np.asarray(x) + span / 2) % span - span / 2


def label_velocities(
    labels: dict[int, np.ndarray], frame_period: float, half: int = 5
) -> dict[tuple[int, int], np.ndarray]:
    """Velocity (vx, vy) of each labelled object by central difference over +/- ``half`` frames.

    This is an inferred quantity: the dataset has no velocity reference. Objects without both neighbours are left out.
    """
    pos = {(k, int(row[0])): row[2:4] for k, rows in labels.items() for row in rows}
    out = {}
    for k, uid in pos:
        a, b = pos.get((k - half, uid)), pos.get((k + half, uid))
        if a is not None and b is not None:
            out[k, uid] = (b - a) / (2 * half * frame_period)
    return out


def detection_counts(refs: list[np.ndarray], ests: list[np.ndarray], gate: float) -> dict[str, int]:
    """Pooled counts over frames. refs and ests hold (N, 2) positions per frame."""
    tp = fn = fp = 0
    for r, e in zip(refs, ests, strict=True):
        n = len(match(r, e, gate))
        tp, fn, fp = tp + n, fn + len(r) - n, fp + len(e) - n
    return {"tp": tp, "fn": fn, "unmatched": fp, "frames": len(refs)}


def rates(c: dict[str, int]) -> dict[str, float]:
    p = c["tp"] / max(c["tp"] + c["unmatched"], 1)
    r = c["tp"] / max(c["tp"] + c["fn"], 1)
    return {
        "recall": r,
        "precision_lower_bound": p,
        "f1": 2 * p * r / max(p + r, 1e-12),
        "unmatched_per_frame": c["unmatched"] / max(c["frames"], 1),
    }


def track_metrics(
    refs: list[dict[int, np.ndarray]],
    tracks: list[dict[int, np.ndarray]],
    gate: float,
    ignore: list[set[int]] | None = None,
) -> dict[str, float]:
    """CLEAR-MOT style counts. refs and tracks map an identity to a position, one dictionary per frame.

    A pair from the previous frame is kept while it stays inside the gate, so identity changes are not
    created by the assignment itself. Objects listed in ``ignore`` for a frame are not scored in that frame,
    but a track on such an object is not counted as unmatched either.
    """
    ignore = ignore or [set()] * len(refs)
    last: dict[int, int] = {}  # reference id -> track id of its latest match
    active: dict[int, int] = {}
    seen: dict[int, int] = defaultdict(int)
    hit: dict[int, int] = defaultdict(int)
    covered: dict[int, bool] = {}
    switches = fragments = unmatched = 0
    errors: list[float] = []
    together: dict[tuple[int, int], int] = defaultdict(int)  # (object, track) -> frames within the gate
    track_frames = 0
    for r, t, skip in zip(refs, tracks, ignore, strict=True):
        pairs = {u: tid for u, tid in active.items() if u in r and tid in t and np.linalg.norm(r[u] - t[tid]) <= gate}
        ru = [u for u in r if u not in pairs]
        tu = [i for i in t if i not in pairs.values()]
        for i, j in match(np.array([r[u] for u in ru]), np.array([t[k] for k in tu]), gate):
            pairs[ru[i]] = tu[j]
        on_ignored = {tid for u, tid in pairs.items() if u in skip}
        track_frames += len(t) - len(on_ignored)
        for u in r:
            for tid in t:
                if u not in skip and tid not in on_ignored and np.linalg.norm(r[u] - t[tid]) <= gate:
                    together[u, tid] += 1
            if u in skip:
                continue
            seen[u] += 1
            if u in pairs:
                hit[u] += 1
                errors.append(float(np.linalg.norm(r[u] - t[pairs[u]])))
                switches += u in last and last[u] != pairs[u]
                fragments += covered.get(u) is False
                last[u] = pairs[u]
                covered[u] = True
            elif u in covered:
                covered[u] = False
        unmatched += len(t) - len(pairs)
        active = pairs
    n, hits = sum(seen.values()), sum(hit.values())
    return {
        "objects": len(seen),
        "object_frames": n,
        "hits": hits,
        "sum_sq_error": float(np.sum(np.square(errors))),
        "id_switches": int(switches),
        "fragments": int(fragments),
        "unmatched": int(unmatched),
        "frames": len(refs),
        "track_frames": track_frames,
        "identity_hits": identity_hits(together),
        "mostly_tracked": int(sum(hit[u] >= 0.8 * seen[u] for u in seen)),
    }


def identity_hits(together: dict[tuple[int, int], int]) -> int:
    """Frames explained by the best one-to-one assignment of tracks to objects over the whole recording (IDTP)."""
    if not together:
        return 0
    us, ts = (sorted({k[i] for k in together}) for i in (0, 1))
    m = np.zeros((len(us), len(ts)))
    for (u, tid), n in together.items():
        m[us.index(u), ts.index(tid)] = n
    i, j = linear_sum_assignment(-m)
    return int(m[i, j].sum())


def summarise_tracks(parts: list[dict[str, float]]) -> dict[str, float | str]:
    """Pool the counts of several recordings into rates."""
    s = {k: sum(p[k] for p in parts) for k in parts[0]}
    n = max(s["object_frames"], 1)
    return {
        "recall": s["hits"] / n,
        "unmatched_per_frame": s["unmatched"] / max(s["frames"], 1),
        "position_rmse_m": float(np.sqrt(s["sum_sq_error"] / max(s["hits"], 1))),
        "mota": 1 - (n - s["hits"] + s["unmatched"] + s["id_switches"]) / n,
        "idf1": 2 * s["identity_hits"] / max(s["object_frames"] + s["track_frames"], 1),
        "id_switches": s["id_switches"],
        "fragments": s["fragments"],
        "mostly_tracked": f"{s['mostly_tracked']}/{s['objects']}",
    }


def bootstrap_interval(
    groups: list, statistic, n: int = 2000, seed: int = 0, level: float = 0.95
) -> tuple[float, float]:
    """Percentile interval of ``statistic(list of groups)`` when whole groups (recordings) are resampled."""
    rng = np.random.default_rng(seed)
    vals = [statistic([groups[i] for i in rng.integers(0, len(groups), len(groups))]) for _ in range(n)]
    lo, hi = np.percentile(vals, [50 * (1 - level), 50 * (1 + level)])
    return float(lo), float(hi)
