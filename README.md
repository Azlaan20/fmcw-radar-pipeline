# FMCW MIMO Radar Pipeline: from raw ADC samples to object tracks

[![CI](https://github.com/Azlaan20/fmcw-radar-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/Azlaan20/fmcw-radar-pipeline/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.10%2B-blue) ![license](https://img.shields.io/badge/license-MIT-green)

A complete, tested signal-processing chain for a **77 GHz TDM-MIMO FMCW automotive radar** written in NumPy/SciPy:
raw IF data simulation → range/Doppler FFT → **CA- and OS-CFAR** → angle estimation on the virtual array
(with **TDM Doppler compensation**) → DBSCAN clustering → **Doppler-aided EKF multi-target tracking**,
evaluated against ground truth with the OSPA metric.

Every block is checked against theory or ground truth: the CFAR detectors reproduce the analytic
P<sub>d</sub>/P<sub>fa</sub>, and the tracker is scored on an urban scene with crossing, oncoming and receding traffic.

<p align="center"><img src="docs/figures/birdseye_tracks.png" width="420"> <img src="docs/figures/range_doppler.png" width="460"></p>

## Key results

All numbers come from `python scripts/run_experiments.py` (see [`docs/figures/results.json`](docs/figures/results.json)).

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
  │  Hann windows, range FFT, Doppler FFT, optional MTI (static clutter removal)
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
- **Tracking.** The radial velocity of a cluster is fused through the Jacobian of `v_r = (x·v_x + y·v_y)/r`.
  The covariance is updated in Joseph form for numerical stability.

<p align="center"><img src="docs/figures/cfar_pd_vs_snr.png" width="400"> <img src="docs/figures/tdm_angle_error.png" width="400"></p>
<p align="center"><img src="docs/figures/ospa.png" width="460"></p>

## Quick start

```bash
git clone https://github.com/Azlaan20/fmcw-radar-pipeline.git
cd fmcw-radar-pipeline
pip install -e ".[dev]"
pytest -q                                   # 11 tests, ~5 s
python scripts/run_experiments.py           # regenerates all figures and results.json (~1 min)
```

Use it on your own scene:

```python
import numpy as np
from radarpipe import RadarConfig, PipelineConfig, RadarPipeline, Target, synthesize_frame

cfg = RadarConfig()
pipe = RadarPipeline(cfg, PipelineConfig(cfar_kind="os"), frame_period=0.05)
car = Target(x=-5.0, y=20.0, vx=4.0, vy=0.0, rcs=10.0, length=4.5, width=1.8)
result = pipe.process(synthesize_frame(cfg, [car], np.random.default_rng(0)))
print(result.points[:, :3])   # x, y, radial velocity of each detection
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
scripts/run_experiments.py   all figures and numbers in this README
tests/                       unit and integration tests
```

## Limitations and next steps

- When a target crosses boresight, its radial velocity drops to zero and MTI suppresses it. This tangential blind spot
  shows up in the OSPA curve around frame 40. A tracker that keeps coasting tracks, or a radar without MTI plus a
  static-object classifier, would close this gap.
- The single ULA gives azimuth only; elevation would need a 2-D virtual array.
- Next steps: an IMM filter (CV + coordinated turn), clustering per track (extended-object tracking), and replaying recorded
  data from TI mmWave sensors through the same chain.

## References

- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014. (CFAR, Doppler processing)
- H. Rohling, "Radar CFAR thresholding in clutter and multiple target situations", *IEEE Trans. AES*, 1983.
- D. Schuhmacher, B.-T. Vo, B.-N. Vo, "A consistent metric for performance evaluation of multi-object filters", *IEEE Trans. SP*, 2008.
- Texas Instruments, "MIMO Radar" application report SWRA554, 2018. (TDM-MIMO and Doppler-induced phase)
- Y. Bar-Shalom, X. R. Li, T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley, 2001.

## License

MIT © Azlaan Ranjha
