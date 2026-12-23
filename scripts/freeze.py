"""Fingerprint of everything that decides a held-out result: code, settings, protocol, data and locked packages.

python scripts/freeze.py --write     before the held-out run
python scripts/freeze.py             afterwards: fails if one of the files is no longer the same

This list belongs to docs/PROTOCOL_HOLD.md and the commit a3de92a, which was made before the held-out run. The list itself
was written afterwards. That of the third protocol, freeze_v3.json, belongs to the tag v0.4.0.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "configs" / "freeze_hold.json"
FILES = (
    "docs/PROTOCOL_V3.md",
    "docs/PROTOCOL_HOLD.md",
    "configs/uw_benchmark_v3.json",
    "configs/uw_manifest.json",
    "requirements-lock.txt",
    "scripts/run_uw_benchmark.py",
    "scripts/uw_extract.py",
    "scripts/uw_hold.py",
    "src/radarpipe/**/*.py",
)

# The release number was raised after the run. It is the only accepted difference.
RELEASE = (b'__version__ = "0.5.0"', b'__version__ = "0.4.0"')


def fingerprint() -> dict[str, str]:
    paths = sorted({p for pattern in FILES for p in ROOT.glob(pattern)})
    # line endings are normalised, so a Windows checkout gives the same values
    return {
        p.relative_to(ROOT).as_posix(): hashlib.sha256(
            p.read_bytes().replace(b"\r\n", b"\n").replace(*RELEASE)
        ).hexdigest()
        for p in paths
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true")
    now = fingerprint()
    if ap.parse_args().write:
        TARGET.write_text(json.dumps(now, indent=1) + "\n", newline="\n")
        return 0
    old = json.loads(TARGET.read_text())
    changed = sorted(k for k in old.keys() | now.keys() if old.get(k) != now.get(k))
    print("\n".join(f"changed since the freeze: {k}" for k in changed) or f"{len(old)} files as frozen")
    return 1 if changed else 0


if __name__ == "__main__":
    sys.exit(main())
