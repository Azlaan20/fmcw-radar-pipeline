# Architecture

```mermaid
flowchart LR
  S[simulate.py<br>synthetic scenes] --> C[raw cube<br>channel x chirp x sample]
  U[datasets/uw.py<br>measured recordings] --> C
  C --> P[processing.py<br>FFTs, MTI] --> D[cfar.py<br>CA / OS] --> A[calibration.py, processing.py<br>phases, TDM, angle]
  A --> K[tracking.py<br>DBSCAN, EKF] --> E[evaluation.py, metrics.py]
  L[labels or synthetic truth] --> E
```

| Part | Task | Knows the truth |
|---|---|---|
| `simulate.py` | synthetic raw data and its truth | yes |
| `datasets/uw.py` | reads one measured recording, checks shapes and values, gives frames with nominal time | returns labels separately |
| `processing.py`, `cfar.py`, `calibration.py`, `tracking.py` | the algorithms | no |
| `pipeline.py` | runs one frame through all steps | no |
| `evaluation.py`, `metrics.py` | matching, rates, MOTA, OSPA, bootstrap | yes |
| `scripts/` | command line programs, plots, download | - |

- **One input format.** Both sources deliver `(virtual channel, chirp, sample)`. The algorithms cannot tell them apart.
- **Time.** `RadarPipeline.process(raw, dt)` takes the time since the last frame. Missing frames show up as a longer step.
- **Configuration.** `RadarConfig` holds the sensor, `PipelineConfig` the algorithm. The defaults are the original ones.
  Measured settings are in `configs/uw_benchmark.json`.
- **Measured benchmark in two steps.** `uw_extract.py` stores every local maximum of the range-Doppler map with its ratio to the CFAR noise
  estimates. `run_uw_benchmark.py` applies thresholds, clustering and trackers to these files, so all variants see the same input.
  A test checks that this gives the same detections as the full detector.
- **Invalid input.** Wrong shapes, non-finite samples, unreadable files, missing variables and non-positive time steps raise an error that names the file or value.
