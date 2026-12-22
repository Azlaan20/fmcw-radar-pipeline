"""Compare a freshly generated results file with the committed one.

python scripts/check_results.py new.json docs/figures/results.json --rel 0.02 --abs 1e-6 --skip runtime
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any


def differences(new: Any, old: Any, rel: float, abs_: float, skip: tuple[str, ...], path: str = "") -> list[str]:
    """Return one line per value that is missing or outside the tolerance."""
    if any(s in path for s in skip):
        return []
    if isinstance(old, dict) and isinstance(new, dict):
        lines = [f"{path}/{k}: only in one file" for k in sorted(set(old) ^ set(new)) if not any(s in k for s in skip)]
        for k in sorted(set(old) & set(new)):
            lines += differences(new[k], old[k], rel, abs_, skip, f"{path}/{k}")
        return lines
    if isinstance(old, list) and isinstance(new, list):
        if len(old) != len(new):
            return [f"{path}: length {len(new)}, expected {len(old)}"]
        return [m for i, (a, b) in enumerate(zip(new, old)) for m in differences(a, b, rel, abs_, skip, f"{path}[{i}]")]
    numbers = all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in (new, old))
    same = math.isclose(new, old, rel_tol=rel, abs_tol=abs_) if numbers else new == old
    return [] if same else [f"{path}: {new}, expected {old}"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("new", type=Path)
    ap.add_argument("expected", type=Path)
    ap.add_argument("--rel", type=float, default=0.02, help="relative tolerance")
    ap.add_argument("--abs", type=float, default=1e-6, dest="abs_", help="absolute tolerance")
    ap.add_argument("--skip", nargs="*", default=[], help="ignore values whose path contains one of these words")
    a = ap.parse_args()
    lines = differences(json.loads(a.new.read_text()), json.loads(a.expected.read_text()), a.rel, a.abs_, tuple(a.skip))
    print("\n".join(lines) if lines else f"{a.new} agrees with {a.expected}")
    return 1 if lines else 0


if __name__ == "__main__":
    sys.exit(main())
