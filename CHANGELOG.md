# Changelog

## 0.5.0 (December 2026)

### Added
- Option `hold_time`: a slow track that is no longer detected keeps its position. Own protocol with three limits, `scripts/uw_hold.py`
- Recall on recordings split into moving, stopped and always still objects

### Known
- The option missed two of its three limits on the twelve held-out recordings (11 % more tracks without a label, MOTA 0.587 instead of 0.618). It is off by default. Standing people stay unsolved on recordings

## 0.4.0 (December 2026)

### Added
- Third protocol on twelve recordings that were never used before, frozen before the run. All six limits met, MOTA 0.618. The missed score of the first protocol (0.598) stays as it is
- Tracker options, all off by default: hide a track after some misses, drop a second track on the same object, use radial speed in the association
- IDF1, an interval over recordings for MOTA, and the scores of version 0.2 on the same recordings
- `scripts/build_replay.py`: what the chain produced on a typical held-out recording, for the demo
- Computing time on 800 recorded frames: median 14 ms, 99th percentile 24 ms

### Known
- With the new settings objects keep their number less often than with version 0.2
- On recorded frames the fast OS-CFAR decides like the full map, but the slow background does not help: 28 % instead of 16 % of the standing people, and seven times more tracks without a label

## 0.3.0 (December 2026)

### Added
- Slow background (`background_time`) that keeps people visible who creep or have just stopped. Optional, needs a radar with stable phase
- Second protocol with frozen settings and fresh random scenes, simulation only. The missed tracking score on recorded data stays as it is
- `scripts/freeze.py` checks in CI that the frozen files are unchanged

### Changed
- OS-CFAR is calculated only at local peaks, and the FFTs use 32 bit. The detections are the same

## 0.2.1 (December 2026)

### Security
- Python 3.11 is now the oldest supported version. Python 3.10 reached its end of life, and the last Pillow release for it has known vulnerabilities. The other pinned versions are unchanged.
- Code scanning with CodeQL and monthly dependency updates

## 0.2.0 (December 2026)

### Added
- Replay of measured raw ADC data (UW dataset, 10 recordings), with download script, checksums and a small test fixture
- Protocol with fixed split, hypotheses and thresholds, held-out result, and figures
- Channel phase calibration, multi-look CFAR thresholds, variable time step, wrapped Doppler innovation, input checks
- Detection and tracking metrics: recall, unmatched objects, MOTA, identity switches, fragments, bootstrap over recordings
- Lock file, type check, format check, coverage limit, comparison of the synthetic results and dependency audit in CI

### Changed
- `ruff format` applied to all files. The defaults of the original pipeline are unchanged, and `docs/figures/results.json` is reproduced exactly.

### Fixed
- The title of the CFAR figure named 140 training cells. The window has 248. The curves and numbers were already computed with 248.

## 0.1.0 (December 2026)

- Synthetic FMCW TDM-MIMO pipeline with CFAR, angle estimation, clustering and tracking
