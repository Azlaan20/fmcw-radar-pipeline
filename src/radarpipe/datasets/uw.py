"""Adapter for the University of Washington raw-ADC dataset (TI AWR1843, 2 TX x 4 RX, TDM-MIMO).

Source: doi:10.21227/xm40-jx59, CC BY 4.0. See DATASET.md for provenance and limitations.

File layout per recording (inside the ZIP written by scripts/download_uw.py, or a folder of the same shape):
    Automotive/<recording>/radar_raw_frame/<6-digit frame>.mat    adcData, complex, (samples, chirps, rx, tx)
    Automotive/<recording>/text_labels/<10-digit frame>.csv       rows: uid, class, px, py, wid, len

Conventions: x to the right, y along boresight, metres, which is the convention of this package.
The files carry no time stamps. Time is the frame number times the nominal frame period of 1/30 s.
"""
from __future__ import annotations

import io
import re
import zipfile
import zlib
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from ..config import RadarConfig

FRAME_PERIOD = 1.0 / 30.0
SHAPE = (128, 255, 4, 2)                   # samples, chirps, receivers, transmitters
CLASSES = {0: "person", 2: "car", 3: "motorbike", 5: "bus", 7: "truck", 80: "cyclist"}
LABEL_COLUMNS = 6
_NAME = re.compile(r"(radar_raw_frame|text_labels)/(\d+)\.(mat|csv)$")


def uw_radar_config() -> RadarConfig:
    """Chirp settings published in config.py of the dataset repository."""
    return RadarConfig(fc=77e9, slope=21e12, fs=4e6, n_samples=128, chirp_period=60e-6, n_chirps=255, n_tx=2, n_rx=4)


@dataclass
class Frame:
    index: int
    time: float                # [s], nominal
    raw: np.ndarray            # (virtual channel, chirp, sample)
    labels: np.ndarray         # (N, 6): uid, class, x, y, width, length


def parse_labels(text: str) -> np.ndarray:
    """Parse one label file. An empty file means "no labelled object"."""
    rows = [line.split(",") for line in text.splitlines() if line.strip()]
    if any(len(r) != LABEL_COLUMNS for r in rows):
        raise ValueError(f"label rows need {LABEL_COLUMNS} columns")
    out = np.array(rows, dtype=float).reshape(-1, LABEL_COLUMNS)
    if not np.all(np.isfinite(out)):
        raise ValueError("label file contains non-finite values")
    return out


def to_cube(adc: np.ndarray) -> np.ndarray:
    """(sample, chirp, rx, tx) -> (tx * n_rx + rx, chirp, sample)."""
    if adc.shape != SHAPE:
        raise ValueError(f"adcData has shape {adc.shape}, expected {SHAPE}")
    if not np.all(np.isfinite(adc)):
        raise ValueError("adcData contains non-finite samples")
    return adc.transpose(3, 2, 1, 0).reshape(SHAPE[2] * SHAPE[3], SHAPE[1], SHAPE[0])


class UWRecording:
    """Random access to one recording. ``path`` is a ZIP file or the folder that holds the two sub-folders."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"{self.path} not found; run scripts/download_uw.py first")
        self.name = self.path.stem
        self._zip = zipfile.ZipFile(self.path) if self.path.is_file() else None
        names = self._zip.namelist() if self._zip else [p.as_posix() for p in self.path.rglob("*") if p.is_file()]
        self._radar: dict[int, str] = {}
        self._labels: dict[int, str] = {}
        for n in names:
            m = _NAME.search(n)
            if m:
                (self._radar if m[3] == "mat" else self._labels)[int(m[2])] = n
        if not self._radar:
            raise ValueError(f"{self.path} contains no radar frames")

    @property
    def radar_frames(self) -> list[int]:
        return sorted(self._radar)

    @property
    def frames(self) -> list[int]:
        """Frames that have both radar data and a label file."""
        return sorted(self._radar.keys() & self._labels.keys())

    @property
    def missing(self) -> list[int]:
        """Gaps in the radar frame numbers between the first and the last frame."""
        have = self.radar_frames
        return sorted(set(range(have[0], have[-1] + 1)) - set(have))

    def _read(self, name: str) -> bytes:
        return self._zip.read(name) if self._zip else Path(name).read_bytes()

    def labels(self, index: int) -> np.ndarray:
        if index not in self._labels:
            raise KeyError(f"no label file for frame {index}")
        return parse_labels(self._read(self._labels[index]).decode("utf-8"))

    def raw(self, index: int) -> np.ndarray:
        if index not in self._radar:
            raise KeyError(f"no radar file for frame {index}")
        try:
            data = loadmat(io.BytesIO(self._read(self._radar[index])))
        except (ValueError, TypeError, OSError, EOFError, zlib.error, zipfile.BadZipFile) as e:
            raise ValueError(f"{self.name} frame {index}: unreadable MAT file ({e})") from e
        if "adcData" not in data:
            raise ValueError(f"{self.name} frame {index}: variable adcData is missing")
        return to_cube(data["adcData"])

    def replay(self, step: int = 1, limit: int | None = None) -> Iterator[Frame]:
        """Frames in time order. Gaps stay visible through ``time``, so a tracker can predict across them."""
        for k in self.frames[::step][:limit]:
            yield Frame(k, k * FRAME_PERIOD, self.raw(k), self.labels(k))
