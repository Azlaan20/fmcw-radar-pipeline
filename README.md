# FMCW MIMO Radar Pipeline: from raw ADC samples to object tracks

[![CI](https://github.com/Azlaan20/fmcw-radar-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/Azlaan20/fmcw-radar-pipeline/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.11%2B-blue) ![license](https://img.shields.io/badge/license-MIT-green)

A complete, tested signal-processing chain for a **77 GHz TDM-MIMO FMCW automotive radar** written in NumPy/SciPy:
raw IF data simulation → range/Doppler FFT → **CA- and OS-CFAR** → angle estimation on the virtual array
(with **TDM Doppler compensation**) → DBSCAN clustering → **Doppler-aided EKF multi-target tracking**,
evaluated on synthetic scenes with exact truth **and on measured raw data of a real 77 GHz radar**.

In simulation, the CFAR detectors reproduce the analytic P<sub>d</sub>/P<sub>fa</sub>. On measured data, the same chain runs on
public recordings with camera labels, with a split and thresholds that were fixed before the final run.

<p align="center"><img src="docs/figures/birdseye_tracks.png" width="420"> <img src="docs/figures/range_doppler.png" width="460"></p>

## At a glance

| | |
|---|---|
| **Goal** | Turn the raw data of a 77 GHz car radar into tracked objects |
| **My role** | Solo project, developed with AI-assisted programming tools |
| **Result** | Moving objects found within 2 m in 92 % of cases on twelve public recordings. Tracking score (MOTA) 0.618, limit 0.60. An earlier test missed the limit with 0.598 |
| **What I learned** | How raw radar data becomes range, speed and angle, step by step |
| **Technology stack** | Python, NumPy, SciPy, GitHub Actions |

## Results on measured data

**Third test, twelve new recordings** (10,758 frames, four days), chosen by name, settings [frozen before the run](docs/PROTOCOL_V3.md), scored once. The reference is a camera method, not a survey. Road users without a label count as errors.

| What | Version 0.4 | Version 0.2 on the same recordings | Limit set before |
|---|---|---|---|
| Moving objects found within 2 m | 0.92 | 0.92 | ≥ 0.80, met |
| Clusters without a labelled partner | 0.44 per frame | 0.41 | ≤ 0.5, met |
| Difference to the labels, RMS | 0.34 m, 2.9° | 0.35 m, 3.0° | ≤ 1 m, ≤ 5°, met |
| **Tracker MOTA** | **0.618** (interval 0.20 to 0.81) | 0.575 | ≥ 0.60, met |
| IDF1: does an object keep its number? | 0.579 | **0.628** | none |
| Identity switches, interruptions | 53, 103 | **29, 24** | none |
| Doppler in the tracker | MOTA 0.618 with, 0.592 without | | none |

**The new tracker is a trade, not a clear win.** It reports fewer tracks without an object, so MOTA rises. But it loses and renumbers objects more often. The interval is wide: two recordings with few moving objects have a MOTA below zero.

**The first test stays missed.** On the five held-out recordings of the first protocol, version 0.2 had a MOTA of **0.598, the limit was 0.60**. That is not repaired by a new test. [All numbers](docs/EVALUATION.md).

Parked and waiting objects are mostly lost (7 % found below 0.25 m/s, 19 % in the first test), because the chain removes static echoes. The next section deals with that.

<p align="center"><img src="docs/figures/measured/frame.png" width="820"></p>

*Measured frame of a held-out recording. The label at x = -8 m is a missed detection. Data: Gao et al., [doi:10.21227/xm40-jx59](https://doi.org/10.21227/xm40-jx59), CC BY 4.0.*

## Standing objects and computing time (version 0.3, simulation only)

Second protocol, [fixed before the run](docs/PROTOCOL_V2.md), new random scenes, scored once. This shows that the method works if the radar behaves as assumed, not that it works on a real one.

| Share of frames with a track within 1 m | Before | With the slow background | Threshold |
|---|---|---|---|
| Creeping, 0.02 to 0.2 m/s | 0.65 | **1.00** | ≥ 0.90, met |
| Walks, then stands still | 0.03 | **1.00** | ≥ 0.90, met |
| The same, weak echo (0.2 m²) | 0.04 | **1.00** | ≥ 0.80, met |
| The same, radar phase drifts | 0.06 | 0.99, **but 9 false tracks per frame** | ≥ 0.80, met |
| Walking, 0.5 to 1.5 m/s | 0.63 | **1.00** | not worse, met |
| Stands still from the start | 0 | 0, part of the background | none |
| Computing time of the whole chain per frame, one thread, median | 151 ms (recorded data, version 0.2) | **14 ms**, 99th percentile 24 ms, longest 28 ms (800 recorded frames). Simulated frames: 13, 19 and 23 ms | 99th percentile ≤ 33.3 ms, met |

**The time is not a real-time claim.** Reading a sensor, the transfer and an operating system with guaranteed response times are not part of it.

**On recorded data the slow background does not deliver this:** 28 % of the labelled people below 0.25 m/s have a track instead of 16 %, and tracks without a label rise from 0.14 to 1.06 per frame ([section 10](docs/EVALUATION.md#10-recorded-frames-for-what-was-only-simulated-before)). The slow background needs a radar whose phase is stable from frame to frame. If it drifts, walls appear as objects, and the option must stay off. It is off by default. After a walking person, a trace remains for a while: 0.12 false tracks per frame instead of 0. Keeping the last position of someone who stops was tried as well and missed two of three limits ([section 11](docs/EVALUATION.md#11-holding-the-track-of-someone-who-stops)). It is off by default.

## Results in simulation

Synthetic data only. These numbers say nothing about a physical radar. All come from `python scripts/run_experiments.py` (see [`docs/figures/results.json`](docs/figures/results.json)).

| What | Result |
|---|---|
| Radar | 0.195 m range resolution, 50 m max range, 0.19 m/s velocity resolution, ±12.2 m/s, 8 virtual channels |
| CFAR false-alarm rate (design 10⁻³) | CA: 0.98·10⁻³, OS: 0.99·10⁻³ (measured on 655k noise cells) |
| CA-CFAR P<sub>d</sub> vs. closed-form Swerling-1 theory | max. deviation 0.005 over 0–26 dB SNR |
| Weak target 1.2 m behind a 23 dB stronger one | found by OS-CFAR in 100 % of trials, by CA-CFAR in 0 % (masking) |
| Azimuth error of a 10 m/s target at 20° | 7.2° without → **0.09° with** TDM Doppler compensation |
| Tracking, urban scene (4 objects, 120 frames) | mean OSPA 1.29 m with Doppler-aided EKF vs. 1.38 m position-only KF (c = 5 m) |

## Pipeline

```
raw cube (8 virtual ch × 128 chirps × 256 samples)
  │  Hann windows, range FFT, Doppler FFT, optional MTI or slow background (static clutter removal)
  ▼
range-Doppler map ──► 2-D CFAR (CA via box filters, or OS via ordered statistics) ──► local-maximum suppression
  │
  ▼  per detection: TDM-MIMO Doppler phase compensation → zero-padded angle FFT → parabolic peak refinement
point cloud [x, y, v_r, SNR]
  │  DBSCAN in (x, y, k·v_r)
  ▼
clusters ──► EKF per track (state x, y, vx, vy; measurement x, y, v_r) + Hungarian GNN association,
             Mahalanobis gating, M-of-N confirmation, miss-based deletion
```

### Design notes

- **Signal model.** Each scatterer adds a beat tone `f_b = 2·S·R/c`, a Doppler phase ramp over slow time and a
  λ/2 array phase. In TDM-MIMO the second transmitter fires one chirp later, so a moving target also picks up the phase
  `4π·v·T_c/λ` between the TX groups. That phase looks like an angle offset and grows linearly with speed (figure below).
  The pipeline removes it using the Doppler estimate of each detection.
- **Extended objects.** Cars are modelled as 8 scatterers on their outline (corners, bumpers, sides), so a car shows up
  as several detections with slightly different radial velocities, as it does in a real 77 GHz radar.
- **CA-CFAR in O(N).** The noise estimate uses two box filters (outer window minus guard window) instead of a loop.
  Doppler wraps around and range is reflected at the edges.
- **OS-CFAR threshold.** The scaling factor α is solved numerically from
  P<sub>fa</sub> = ∏<sub>i=0</sub><sup>k−1</sup> (N−i)/(N−i+α) (Rohling, 1983), and a unit test checks it.
- **OS-CFAR only where it matters.** Only local peaks can become detections, so only they are tested. The detections stay the same,
  checked cell by cell.
- **Tracking.** The radial velocity of a cluster is fused through the Jacobian of `v_r = (x·v_x + y·v_y)/r`.
  The covariance is updated in Joseph form for numerical stability.

<p align="center"><img src="docs/figures/cfar_pd_vs_snr.png" width="400"> <img src="docs/figures/tdm_angle_error.png" width="400"></p>
<p align="center"><img src="docs/figures/ospa.png" width="460"></p>

## Quick start

```bash
git clone https://github.com/Azlaan20/fmcw-radar-pipeline.git
cd fmcw-radar-pipeline
pip install -e ".[dev]"
pytest -q                                   # ~15 s
python scripts/run_experiments.py           # regenerates all figures and results.json (~1 min)
```

The measured evaluation needs a 4.6 GB download, see [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

Use it on your own scene:

```python
import numpy as np
from radarpipe import RadarConfig, PipelineConfig, RadarPipeline, Target, synthesize_frame

cfg = RadarConfig()
pipe = RadarPipeline(cfg, PipelineConfig(cfar_kind="os"), frame_period=0.05)
car = Target(x=-5.0, y=20.0, vx=4.0, vy=0.0, rcs=10.0, length=4.5, width=1.8)
result = pipe.process(synthesize_frame(cfg, [car], np.random.default_rng(0)))
print(result.points[:, :3])  # x, y, radial velocity of each detection
```

## Repository layout

```
src/radarpipe/
  config.py      radar parameters and derived resolutions / limits
  simulate.py    scene, extended targets, IF-signal synthesis (radar equation, noise)
  processing.py  range-Doppler FFT, MTI, TDM compensation, angle estimation
  cfar.py        CA-CFAR, OS-CFAR, peak suppression, analytic Pd/Pfa
  tracking.py    DBSCAN clustering, EKF multi-target tracker
  metrics.py     OSPA distance, detection matching
  pipeline.py    the full chain per frame
  datasets/uw.py  reader for the measured recordings
  calibration.py  channel phases from targets of opportunity
  evaluation.py   matching, MOTA, bootstrap
scripts/run_experiments.py   synthetic figures and numbers
scripts/*uw*.py              download, calibration, scoring and figures of the measured evaluation
configs/, results/           settings, checksums and stored results of the measured evaluation
tests/                       unit and integration tests, with three measured frames
```

Documents: [architecture](docs/ARCHITECTURE.md), [datasets](docs/DATASET.md), [methodology](docs/METHODOLOGY.md), [evaluation](docs/EVALUATION.md),
[reproducibility](docs/REPRODUCIBILITY.md), [security](SECURITY.md), [changelog](CHANGELOG.md).

## Limitations and next steps

- When a target crosses boresight, its radial velocity drops to zero and MTI suppresses it. This tangential blind spot
  shows up in the OSPA curve around frame 40. A tracker that keeps coasting tracks, or a radar without MTI plus a
  static-object classifier, would close this gap.
- The single ULA gives azimuth only; elevation would need a 2-D virtual array.
- The measured reference is a camera method with unknown accuracy. Detection probability at a known SNR, radar cross-section and
  velocity accuracy are only checked in simulation.
- Next steps: an IMM filter (CV + coordinated turn), clustering per track (extended-object tracking), a classifier for static
  objects, and recordings with a surveyed reference.

## References

- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014. (CFAR, Doppler processing)
- H. Rohling, "Radar CFAR thresholding in clutter and multiple target situations", *IEEE Trans. AES*, 1983.
- D. Schuhmacher, B.-T. Vo, B.-N. Vo, "A consistent metric for performance evaluation of multi-object filters", *IEEE Trans. SP*, 2008.
- Texas Instruments, "MIMO Radar" application report SWRA554, 2018. (TDM-MIMO and Doppler-induced phase)
- Y. Bar-Shalom, X. R. Li, T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley, 2001.

## License

MIT © Azlaan Ranjha. The measured frames in `tests/fixtures` and figures made from the UW dataset are based on data by X. Gao et al. under CC BY 4.0.
