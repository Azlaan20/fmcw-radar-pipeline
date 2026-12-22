"""Fetch selected recordings of the public UW raw-ADC radar dataset.

    python scripts/download_uw.py --data-dir data/uw [--recordings 2019_04_09_bms1000 ...]

The authors publish one 15.8 GB archive (Automotive.zip). This script reads the archive index with HTTP
range requests and copies only the radar and label members of the chosen recordings, byte for byte, into one
small ZIP file per recording. Camera images are never downloaded: the pipeline does not need them and they
show members of the public. The CRC-32 values of the original archive are kept, so every member can be verified.

Dataset: X. Gao, Y. Luo, G. Xing, S. Roy, H. Liu, "Raw ADC Data of 77GHz MMWave radar for Automotive Object
Detection", IEEE DataPort, 2022, doi:10.21227/xm40-jx59, licence CC BY 4.0.
"""

from __future__ import annotations

import argparse
import hashlib
import http.cookiejar
import json
import re
import struct
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path

FILE_ID = "1OfqXXgoFg6xRYZkRqPJye4cQ29Fomh3l"  # link published in the authors' GitHub README
ARCHIVE_SIZE = 15_798_165_115  # bytes; a different size means a different version
MANIFEST = Path(__file__).resolve().parents[1] / "configs" / "uw_manifest.json"
CHUNK = 16 * 1024 * 1024


class RemoteArchive:
    def __init__(self) -> None:
        self.opener = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
        self.opener.addheaders = [("User-Agent", "Mozilla/5.0")]
        page = (
            self.opener.open(f"https://drive.usercontent.google.com/download?id={FILE_ID}&export=download", timeout=60)
            .read()
            .decode("utf8", "replace")
        )
        fields = dict(re.findall(r'name="(\w+)" value="([^"]*)"', page))
        if "confirm" not in fields:
            raise RuntimeError("Google Drive did not offer the file (quota or changed page). Try again later.")
        self.url = "https://drive.usercontent.google.com/download?" + "&".join(f"{k}={v}" for k, v in fields.items())

    def read(self, start: int, end: int) -> bytes:
        """Bytes [start, end) of the archive, with retries."""
        for attempt in range(6):
            try:
                req = urllib.request.Request(self.url, headers={"Range": f"bytes={start}-{end - 1}"})
                with self.opener.open(req, timeout=120) as r:
                    total = int(r.headers["Content-Range"].split("/")[1])
                    if r.status != 206 or total != ARCHIVE_SIZE:
                        raise RuntimeError(f"unexpected archive version: {total} bytes")
                    data = r.read()
                if len(data) == end - start:
                    return data
            except (OSError, TypeError):
                pass
            time.sleep(2**attempt)
        raise RuntimeError(f"could not read bytes {start}-{end}")

    def index(self) -> list[dict]:
        """Central directory entries (ZIP64 aware)."""
        tail = self.read(ARCHIVE_SIZE - 65536, ARCHIVE_SIZE)
        i = tail.rfind(b"PK\x06\x06")
        cd_size, cd_offset = struct.unpack("<QQ", tail[i + 40 : i + 56])
        cd = self.read(cd_offset, cd_offset + cd_size)
        entries, p = [], 0
        while cd[p : p + 4] == b"PK\x01\x02":
            csize, usize, n_name, n_extra, n_comment = struct.unpack("<IIHHH", cd[p + 20 : p + 34])
            (offset,) = struct.unpack("<I", cd[p + 42 : p + 46])
            name = cd[p + 46 : p + 46 + n_name].decode()
            extra, q = cd[p + 46 + n_name : p + 46 + n_name + n_extra], 0
            while q + 4 <= len(extra):
                tag, size = struct.unpack("<HH", extra[q : q + 4])
                if tag == 1 and offset == 0xFFFFFFFF:
                    skip = 8 * (usize == 0xFFFFFFFF) + 8 * (csize == 0xFFFFFFFF)
                    (offset,) = struct.unpack("<Q", extra[q + 4 + skip : q + 12 + skip])
                q += 4 + size
            entries.append({"name": name, "offset": offset, "header": cd[p : p + 46]})
            p += 46 + n_name + n_extra + n_comment
        entries.sort(key=lambda e: e["offset"])
        for a, b in pairwise(entries):
            a["end"] = b["offset"]
        entries[-1]["end"] = cd_offset
        return entries


def fetch_recording(arc: RemoteArchive, entries: list[dict], name: str, out: Path) -> None:
    """Copy the radar and label members of one recording into ``out`` as a valid ZIP file."""
    prefixes = (f"Automotive/{name}/radar_raw_frame/", f"Automotive/{name}/text_labels/")
    chosen = [e for e in entries if e["name"].startswith(prefixes) and not e["name"].endswith("/")]
    if not chosen:
        raise ValueError(f"unknown recording: {name}")
    spans: list[list[int]] = []  # merge neighbours into large reads
    for e in chosen:
        if spans and spans[-1][1] == e["offset"] and e["end"] - spans[-1][0] <= CHUNK:
            spans[-1][1] = e["end"]
        else:
            spans.append([e["offset"], e["end"]])
    tmp = out.with_suffix(".part")
    base: dict[int, int] = {}
    with ThreadPoolExecutor(4) as pool, tmp.open("wb") as fh:
        for (start, _), data in zip(spans, pool.map(lambda s: arc.read(*s), spans)):
            base[start] = fh.tell()
            fh.write(data)
        cd_start, starts, j = fh.tell(), [s[0] for s in spans], 0
        for e in chosen:
            while j + 1 < len(starts) and starts[j + 1] <= e["offset"]:
                j += 1
            local = base[starts[j]] + e["offset"] - starts[j]
            raw = e["name"].encode()
            h = bytearray(e["header"])
            struct.pack_into("<HHH", h, 28, len(raw), 0, 0)
            struct.pack_into("<I", h, 42, local)
            fh.write(bytes(h) + raw)
        size = fh.tell() - cd_start
        fh.write(struct.pack("<IHHHHIIH", 0x06054B50, 0, 0, len(chosen), len(chosen), size, cd_start, 0))
    with zipfile.ZipFile(tmp) as z:
        bad = z.testzip()
    if bad:
        raise RuntimeError(f"CRC mismatch in {name}: {bad}")
    tmp.replace(out)


def sha256(path: Path) -> str:
    with path.open("rb") as fh:
        return (
            hashlib.file_digest(fh, "sha256").hexdigest()
            if hasattr(hashlib, "file_digest")
            else hashlib.sha256(fh.read()).hexdigest()
        )


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", type=Path, default=Path("data/uw"))
    ap.add_argument("--recordings", nargs="*", default=list(manifest["recordings"]))
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    args.data_dir.mkdir(parents=True, exist_ok=True)
    arc = entries = None
    for name in args.recordings:
        out = args.data_dir / f"{name}.zip"
        if not out.exists() and not args.verify_only:
            if arc is None:
                arc = RemoteArchive()
                entries = arc.index()
            fetch_recording(arc, entries, name, out)
        digest = sha256(out)
        want = manifest["recordings"].get(name, {}).get("sha256")
        state = "ok" if digest == want else ("not in manifest" if want is None else "CHECKSUM MISMATCH")
        print(f"{name} {out.stat().st_size} {digest} {state}", flush=True)
        if want and digest != want:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
