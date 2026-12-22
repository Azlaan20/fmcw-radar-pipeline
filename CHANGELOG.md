# Changelog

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
