# Evaluation

Three kinds of evidence, kept apart:

| Kind | What it shows | Where |
|---|---|---|
| Synthetic | the algorithms do what the theory says, with exact truth | section 1 |
| Measured, compared with camera labels | behaviour on real 77 GHz data; the reference itself has errors | sections 2 to 4 |
| Synthetic faults on measured input | sensitivity to gaps, time and position noise | section 5 |

## 1. Synthetic baseline

Unchanged since version 0.1.0 and reproduced exactly: [`results.json`](figures/results.json).
Design false-alarm rate 10⁻³, measured 0.98·10⁻³ (CA) and 0.99·10⁻³ (OS). Weak target 1.2 m behind a 23 dB stronger one: found in 100 % (OS) and 0 % (CA) of the trials.
Largest azimuth error of a moving target 7.24° without and 0.09° with TDM correction. Mean OSPA 1.293 m (CA) and 1.519 m (OS).
So OS-CFAR was not better in every synthetic test.

## 2. Measured data, held-out recordings

5 recordings from 9 and 29 May 2019, 4485 frames, 6384 moving object-frames. Split, settings and thresholds were committed first
([protocol](PROTOCOL_UW.md)). Scored once: [`uw_heldout.json`](../results/uw_heldout.json).

| Threshold | Result | Met |
|---|---|---|
| A1 recall of moving objects ≥ 0.80 | 0.814, interval 0.742 to 0.885 | yes, but the interval includes values below the threshold |
| A2 unmatched clusters per frame ≤ 0.5 | 0.330 | yes |
| A3 range difference to the label ≤ 1.0 m RMS | 0.383 m | yes |
| A4 azimuth difference to the label ≤ 5° RMS | 2.60° | yes |
| **A5 MOTA ≥ 0.60** | **0.598** | **no** |
| A6 recall loss with 0.33 s gaps ≤ 0.05 | 0.000 | yes |

The miss of A5 is small, but it is a miss. The tracker was not tuned again.

### Detectors

| Setting | Recall | F1 (lower bound) | Unmatched per frame | Development: recall, F1 |
|---|---|---|---|---|
| CA, original | 0.648 | 0.732 | 0.174 | 0.735, 0.812 |
| OS, original | 0.745 | 0.765 | 0.290 | 0.819, 0.841 |
| **OS, tuned clustering (primary)** | **0.814** | **0.796** | 0.330 | 0.855, 0.853 |
| OS, 8-look threshold | 0.847 | 0.774 | 0.485 | 0.891, 0.834 |

<p align="center"><img src="figures/measured/heldout_recordings.png" width="820"></p>

*Result per held-out recording. The dashed lines are the thresholds for all recordings together.*

<p align="center"><img src="figures/measured/detection_curve.png" width="520"></p>

*Threshold sweep on the development recordings and the four settings on the held-out recordings. The sweep uses the 8-look formula and a clustering radius of 1.5 m.*

### Trackers

| Setting | MOTA | Recall | Unmatched per frame | Position RMSE | Identity switches | Fragments | OSPA |
|---|---|---|---|---|---|---|---|
| Doppler EKF, original | 0.528 | 0.882 | 0.495 | 0.679 m | 20 | 41 | 2.48 m |
| **Doppler EKF, tuned (primary)** | **0.598** | 0.868 | 0.377 | 0.667 m | 17 | 39 | 2.36 m |
| Position-only KF, tuned | 0.597 | 0.872 | 0.383 | 0.673 m | 18 | 41 | 2.37 m |

<p align="center"><img src="figures/measured/tracks.png" width="480"></p>

*Ten seconds of a held-out recording.*

### Hypotheses

| | Result |
|---|---|
| H1 OS finds more than CA | supported, 0.745 against 0.648 |
| H2 smaller clustering radius raises F1 | supported, 0.796 against 0.765 |
| H3 tuned tracker has the higher MOTA | supported, 0.598 against 0.528 |
| H4 Doppler changes MOTA by less than 0.03 | supported, 0.001. **In these scenes Doppler fusion gives no practical gain** |
| H5 TDM correction reduces the speed-dependent angle error | supported in 5 of 5 recordings, see section 3 |

No significance test was made. Five recordings from one campus are too few for a general statement.

## 3. Which processing stages were checked with measured data

| Stage | Status | Evidence |
|---|---|---|
| Reading raw samples, range FFT | checked | range difference to the labels: bias 0.06 m, 0.38 m RMS |
| Doppler FFT | partly | against label differences 1.07 m/s RMS, median 0.44 m/s. The label speed is noisy, so this is mainly the error of the reference |
| CFAR false-alarm rate | checked on one recording | 421,200 cells without targets, table below |
| CFAR detection probability at a known SNR | **not checked** | no reference for the SNR. Synthetic only |
| TDM correction | checked without labels | slope of the azimuth error over speed: 1.14 to 1.33 °/(m/s) without, 0.16 to 0.40 with correction, 5 held-out recordings |
| Channel calibration | repeatable, benefit not shown | the camera labels are too coarse: 2.60° RMS with and 2.61° without all corrections |
| Clustering, tracking | checked against camera labels | section 2 |
| Radar equation, elevation, moving platform | **not checked** | not in the data |

The angle reference of the TDM test uses each transmitter group alone, so no TDM phase can enter it. On the development recordings the
correction helped in 2 of 3. In the third, the slope changed from 0.40 to -0.55.

| Design rate | CA, one look | OS, one look | CA, 8 looks | OS, 8 looks |
|---|---|---|---|---|
| 10⁻² | 0 | 0 | 1.4·10⁻² | 1.2·10⁻² |
| 10⁻³ | 0 | 0 | 1.7·10⁻³ | 1.4·10⁻³ |
| 10⁻⁵ | 0 | 0 | 3.8·10⁻⁵ | 2.8·10⁻⁵ |

The original one-look formula is far too strict for a map averaged over eight channels. The 8-look formula is close but optimistic by a factor of 1.2 to 3.8,
probably because neighbouring cells and channels are not fully independent.

## 4. Where it fails

<p align="center"><img src="figures/measured/frame.png" width="820"></p>

*One held-out frame. The label at x = -8 m has no radar cluster: a missed detection.*

- **Slow and parked objects.** Below 0.25 m/s only 19 % of the labelled objects are found. This follows from the clutter removal. Without it, a radar point lies
  within 1 m of 60 % of the static objects, but by chance it would be 12 %, and there are 22 static points per frame. So the energy is there, but this chain cannot classify it.
- **Neighbours at the same range.** Recall is 0.72 with another object within 1.5 m in range and 0.88 without.
- **Classes.** Cars reach 0.67 (268 object-frames), pedestrians 0.78, cyclists 0.86.
- **One bad recording.** `2019_05_29_bcms000` has MOTA 0.09, although its recall is the second highest (0.89). It has 568 clusters without a labelled partner, mostly 14 to 23 m away, where at most
  two objects are labelled in any frame. Unlabelled road users would explain this, but it was not checked, because the camera images were not downloaded.
- **Development was easier.** All settings lose 0.04 to 0.09 recall from development to held-out data. Development numbers would have been too good.

## 5. Synthetic faults on measured input

<p align="center"><img src="figures/measured/gaps.png" width="520"></p>

| Fault, once every 5 s | Track recall |
|---|---|
| none | 0.868 |
| no frames for 0.33 s / 1.0 s, time step known | 0.868 / 0.862 |
| no detections in 10 / 30 frames, 6 misses allowed | 0.821 / 0.720 |
| no detections in 30 frames, 30 misses allowed | 0.886 |

Allowing 30 misses bridges the gaps but keeps false tracks alive: MOTA without faults falls from 0.598 to 0.495. Noise on time stamps and positions changed recall by at most 0.013. All cases are in the result file.

## 6. Computing time

AMD Zen 3 laptop CPU, one process, one BLAS thread, Python 3.11, NumPy 2.4, file reading excluded, 60 frames each.

| | Median | 95th percentile | Sensor period |
|---|---|---|---|
| CA-CFAR chain | 36 ms | 40 ms | 33 ms |
| OS-CFAR chain | 151 ms | 175 ms | 33 ms |

Peak memory 466 MB. Neither chain keeps up with the 30 Hz sensor in this measurement. **This is offline processing.**

## 7. Limits of this evaluation

- Camera labels are the only reference. Errors of radar and labels cannot be separated.
- Same sensor and campus in development and held-out data, only the days differ.
- The held-out recordings have been seen now. A later change needs new recordings for an unbiased score.
- No independent person has reviewed the choice of data, the protocol or the interpretation.
