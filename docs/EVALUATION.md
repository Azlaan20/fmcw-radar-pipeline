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

## 6. Computing time of version 0.2

AMD Zen 3 laptop CPU, one process, one BLAS thread, Python 3.11, NumPy 2.4, file reading excluded, 60 frames each.

| | Median | 95th percentile | Sensor period |
|---|---|---|---|
| CA-CFAR chain | 36 ms | 40 ms | 33 ms |
| OS-CFAR chain | 151 ms | 175 ms | 33 ms |

Peak memory 466 MB. Neither chain keeps up with the 30 Hz sensor in this measurement. **This is offline processing.** Newer numbers are in section 8.

## 7. Limits of this evaluation

- Camera labels are the only reference. Errors of radar and labels cannot be separated.
- Same sensor and campus in development and held-out data, only the days differ.
- The held-out recordings of this section have been seen now. Section 9 uses new ones.
- No independent person has reviewed the choice of data, the protocol or the interpretation.

## 8. Second protocol: standing objects and computing time

Simulation only, [frozen before the run](PROTOCOL_V2.md), scored once on seeds 5000 to 5019: [`synthetic_v2_heldout.json`](../results/synthetic_v2_heldout.json).
"Tracked" is the share of frames with a track within 1 m of the person, with a 95 % interval over the runs.

| Case | Runs | Before | New | False tracks per frame, before → new |
|---|---|---|---|---|
| Creeping, 0.02 to 0.2 m/s | 80 | 0.654 (0.575 to 0.726) | 1.000 | 0 → 0.002 |
| Walking, 0.5 to 1.5 m/s | 60 | 0.631 (0.558 to 0.702) | 0.999 (0.997 to 1.000) | 0.0004 → 0.123 |
| Stops | 20 | 0.029 (0.015 to 0.044) | 1.000 | 0 → 0.011 |
| Stops, phase drifts 5° per frame | 20 | 0.055 (0.043 to 0.068) | 0.995 (0.984 to 1.000) | 0 → **9.14** |
| Stops, weak echo | 20 | 0.040 (0.024 to 0.055) | 1.000 | 0 → 0.008 |
| Stands still from the start | 20 | 0 | 0 | 0 → 0 |

| | Criterion | Result | Met |
|---|---|---|---|
| R1 | same decisions as the full OS-CFAR map | 0 different cells, 1753 detections in 60 frames | yes |
| R2 | time per frame, 99th percentile ≤ 33.3 ms | 18.8 ms, longest 23.1 ms | yes |
| S1 | creeping ≥ 0.90 | 1.000 | yes |
| S2 | stops ≥ 0.90 | 1.000 | yes |
| S3 | drifting phase, weak echo ≥ 0.80 | 0.995, 1.000 | yes |
| S4 | walking not worse | 0.999 against 0.631 | yes |
| S5 | false tracks ≤ 0.20 in creeping, walking, stops | 0.002, 0.123, 0.011 | yes |

**Computing time**, from the raw cube to the tracks: [`timing_v2.json`](../results/timing_v2.json). 600 simulated frames of 8 × 255 × 128 samples, one thread, idle laptop with 12 logical CPUs
(AMD64 Family 25 Model 80), Windows 11, Python 3.12.7, NumPy 2.5.5.

| | Median | 95 % | 99 % | Longest | Frames over 33.3 ms | Peak memory of one frame |
|---|---|---|---|---|---|---|
| mean of the frame, fast OS-CFAR | 16.7 ms | 20.8 ms | 24.9 ms | 27.0 ms | 0 | 15 MB |
| slow background, fast OS-CFAR | 13.4 ms | 16.0 ms | 18.8 ms | 23.1 ms | 0 | 12 MB |
| OS-CFAR on the full map, this step alone | 69 ms | | | | | |

Simulated and recorded frames are not the same, so the factor to the 151 ms of section 6 is only approximate. More objects in a scene mean more peaks and more time.
Reading a sensor and the pauses of a normal operating system are not included: no real-time claim follows.

**How to read this**

- A share of 1.000 comes from an easy scene: one person, point-like, free line of sight, known walls. A real scene is harder. The first protocol lost 0.04 to 0.09 recall between two sets of *real* recordings alone.
- S3 is met by its wording, and still the method is unusable when the phase drifts: nine false tracks in every frame. The criterion was too weak. The case therefore counts as a **limitation**.
- A5 of the first protocol (MOTA 0.598, limit 0.60) stays missed.

## 9. Third protocol: twelve new recordings

[Frozen before the run](PROTOCOL_V3.md), scored once: [`uw_v3_heldout.json`](../results/uw_v3_heldout.json). 10,758 frames, 9,564 moving object-frames. No program of this project had read these recordings before.

| | Criterion | Result | Met |
|---|---|---|---|
| A1 | recall of moving objects ≥ 0.80 | 0.921 | yes |
| A2 | unmatched clusters per frame ≤ 0.5 | 0.435 | yes |
| A3 | range difference ≤ 1.0 m RMS | 0.343 m | yes |
| A4 | azimuth difference ≤ 5° RMS | 2.94° | yes |
| A5 | MOTA ≥ 0.60 | 0.618, interval over recordings 0.20 to 0.81 | yes, but the interval reaches far below the limit |
| A6 | recall loss with 0.33 s gaps ≤ 0.05 | 0.003 | yes |

| Tracker, same recordings | MOTA | IDF1 | Recall | Unmatched per frame | Identity switches | Interruptions | OSPA |
|---|---|---|---|---|---|---|---|
| Version 0.2 | 0.575 | **0.628** | **0.959** | 0.338 | **29** | **24** | 1.65 m |
| **New (primary)** | **0.618** | 0.579 | 0.912 | **0.256** | 53 | 103 | **1.58 m** |
| New, radial speed in the update only | 0.601 | 0.572 | 0.912 | 0.270 | 69 | 109 | 1.59 m |
| New, no radial speed | 0.592 | 0.589 | 0.910 | 0.275 | 75 | 99 | 1.60 m |

- **H6 holds:** MOTA is higher than with version 0.2. **It is bought with identity.** A track that is hidden after two misses shows up as an interruption, and a stricter confirmation costs recall. Who needs stable numbers should use version 0.2, whose settings are still the default.
- **H7 holds, just:** radial speed changes MOTA by 0.026, the limit was 0.03. Its use in the association brings 0.017, in the update 0.009. The first test had shown 0.001. IDF1 does not gain.

| Recording | Moving object-frames | Version 0.2 | New |
|---|---|---|---|
| 04-09 pms2000 | 1,549 | 0.943 | 0.851 |
| 04-09 pms3000 | 1,311 | 0.913 | 0.857 |
| 04-30 **cm1s000** | 77 | -2.338 | **-1.429** |
| 04-30 mlms001 | 2,081 | 0.727 | 0.755 |
| 04-30 pbms002 | 1,427 | 0.973 | 0.968 |
| 04-30 pcms001 | 1,312 | 0.421 | 0.636 |
| 05-09 bm1s007 | 523 | 0.809 | 0.811 |
| 05-09 cm1s003 | 129 | 0.884 | 0.713 |
| 05-09 **pcms002** | 1,040 | 0.046 | **0.189** |
| 05-29 **cm1s014** | 115 | -0.365 | **-0.061** |
| 04-30 pbss000, 05-29 pcms005 | 0 | no score | no score |

<p align="center"><img src="figures/measured/v3_recordings.png" width="640"></p>

- The new tracker is better in six of ten recordings and worse in four. It wins where many unlabelled tracks appear, and loses with a few well separated pedestrians.
- MOTA below zero means more errors than objects. cm1s000 and cm1s014 have only 77 and 115 moving object-frames, so every other track weighs heavily.
- pbss000 has only standing people and pcms005 has no labels at all. They have no score of their own, but their unmatched tracks are part of the total.
- Below 0.25 m/s the chain finds 7 % of the labelled objects.

<p align="center"><img src="figures/measured/v3_failure.png" width="440"> <img src="figures/measured/range_angle.png" width="440"></p>

*Left: where the errors of a weak recording are. The long orange lines move like real objects, but no camera label belongs to them. Right: range and angle in one recorded frame. With eight channels one person is spread over about 15 degrees.*

**What this does not show:** another place, another sensor or a surveyed reference. The camera images were not looked at, so it is unknown how many unmatched tracks are real road users.

## 10. Recorded frames for what was only simulated before

Section 8 rests on simulation. Its three points were checked again on the ten development recordings: [`uw_v4_checks.json`](../results/uw_v4_checks.json). This is an analysis of known data, without limits.

**1. The fast OS-CFAR decides like the full map.** 150 recorded frames, 2,226 detections, **0 different cells**.

**2. Standing people: the slow background does not work on these recordings.**

| 900 frames of each recording | Labelled objects below 0.25 m/s with a track | Above 0.5 m/s | Tracks without a label, per frame |
|---|---|---|---|
| Mean of the frame, as in the third protocol | 16 % | 84 % | 0.14 |
| Slow background | **28 %** | 86 % | **1.06** |
| Slow background, points below 0.05 m/s dropped | 16 % | 86 % | 0.19 |

In simulation the slow background kept 100 % of the people who stop. Here it keeps 28 %, and there are seven times more tracks without a label. Two reasons are visible in the data. The static part of the signal is not constant: its phase changes by 0.5° to 16° from frame to frame, and its likeness to the first frame falls to 0.57 in one recording. And someone who stands still from the start is absorbed like a wall. **Finding standing people stays unsolved on measured data.** The option is off by default.

**3. Computing time on recorded frames.** 800 frames, one thread, a laptop with little other work, from the raw cube to the tracks without reading the file.

| | Median | 95 % | 99 % | Longest | Frames over 33.3 ms |
|---|---|---|---|---|---|
| Mean of the frame, as in the third protocol | 13.6 ms | 19.6 ms | 23.5 ms | 28.0 ms | 0 |
| Slow background | 14.5 ms | 21.5 ms | 28.6 ms | 35.7 ms | 2 |

The same chain needed 151 ms before, on the same kind of data. It is still no real-time claim, see section 8.

## 11. Holding the track of someone who stops

Protocol with limits, written before the held-out run: [`PROTOCOL_HOLD.md`](PROTOCOL_HOLD.md). The recordings had been used in the third protocol, so this is **no fresh test**. An object that is no longer detected keeps its last position for 10 s if it was slower than 0.3 m/s.

| Twelve held-out recordings | Without | With | Limit | |
|---|---|---|---|---|
| Z1 stopped objects with a track (1,333 labels) | 42.5 % | 43.3 % | higher | met, but by too little to matter |
| Z2 tracks without a label, per frame | 0.256 | 0.284 | at most + 5 % | **missed**, + 11 % |
| Z3 MOTA of the moving objects | 0.618 | 0.587 | at most - 0.005 | **missed** |
| Objects that never move (7,164 labels) with a track | 0.5 % | 0.5 % | none | cannot be helped this way |

**The option does not help and stays off.** On the development recordings it looked harmless: 42.3 % instead of 38.9 %, and no additional wrong track. That did not carry over. Looking at the recordings afterwards shows why:

- **The harm comes from one track.** In `05_09_bm1s007` an object leaves at the edge of the camera's view. Its last position is kept for 10 s, 8 to 11 m from the nearest label. The other eleven recordings are unchanged or slightly better.
- **There was little to gain.** The same recording holds 777 of the 1,333 "stopped" labels, and only 8 % of them have a track. Most of these objects stood there all the time. One jump of the camera position made them count as moving once. In the other recordings about 90 % of the stopped objects already have a track without the option, because the pauses are short.

A rule for objects at the edge might remove the harm. It was not added, because it would be fitted to recordings that are already known.

So three ways have now been tried on recordings: a slow background (28 % found, seven times more wrong tracks), the same without very slow points (no gain) and this one. Someone who stands still from the start remains the main weakness of the chain. The run without the option repeats the third protocol from the raw files with the same MOTA of 0.618.
