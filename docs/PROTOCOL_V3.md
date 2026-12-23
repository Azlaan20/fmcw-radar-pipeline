# Third protocol: twelve new recordings

Written and committed before any program of this project read one of the twelve recordings named below. The [first protocol](PROTOCOL_UW.md) and its result stay as they are: **the tracker missed its limit there, MOTA 0.598 instead of 0.60.** This is a new test with a changed tracker, not a repetition of the old one.

## Why the old score was missed

Looked up on the recordings that had been seen, frame by frame:

- **Tracks that go on without an object.** The tracker reported a track for up to 6 frames after its last measurement. In the worst recording 213 of 584 unmatched reports came from this.
- **Two tracks on one car.** A car gives several clusters. 138 of the 584 were a second track next to a correct one.
- **Objects without a track although the radar saw something.** In `mlms003`, 376 of 507 missed object-frames had a cluster within 2 m. Either two neighbours shared one cluster, or the track was not confirmed yet. Which of the two was not counted.
- **Road users without a label** cannot be told from false tracks. They stay in the count as errors.

## What changed

| | Version 0.2 | Now |
|---|---|---|
| Clustering radius | 1.5 m | 1.2 m |
| A track is reported | until it is deleted | while it has at most 2 misses in a row |
| A track is deleted after | 6 misses | 10 misses, so it can pick up its object again |
| A track is confirmed after | 6 hits in 8 frames | 8 in 10 |
| Two confirmed tracks closer than 3 m, speed difference below 1.5 m/s, for 8 frames | both stay | the younger one is dropped |
| Association | position | position and radial speed |

These values were chosen by comparing about 60 settings on the ten old recordings. **So the scores on them are optimistic.** Dropping one of two tracks can also remove a real person who walks close to another.

| Ten old recordings, all seen | MOTA | IDF1 | Recall | Identity switches |
|---|---|---|---|---|
| Version 0.2 | 0.657 | 0.617 | 0.873 | 27 |
| Now | 0.691 | 0.638 | 0.851 | 46 |
| Now, no radial speed at all | 0.678 | 0.642 | 0.850 | 43 |

## Data

| | Recordings | Use |
|---|---|---|
| Development | the ten recordings of the first protocol, development and held-out | all choices above |
| **Held out** | `2019_04_09_pms2000`, `pms3000`, `2019_04_30_cm1s000`, `mlms001`, `pbms002`, `pbss000`, `pcms001`, `2019_05_09_bm1s007`, `cm1s003`, `pcms002`, `2019_05_29_cm1s014`, `pcms005` | final score, once |

They were selected by name before any was opened: pedestrians, cyclists, cars and mixed traffic, from all four days. **The days are the same as in the development data**, because the dataset has only four with this format that were downloaded. Same sensor and same labelling method. So this is a new sample of scenes, not of places or devices.

## Acceptance criteria

The six criteria, limits and definitions of the [first protocol](PROTOCOL_UW.md), unchanged. The counting rules for MOTA are unchanged too, and the old result file is reproduced with today's code.

| | Quantity, detector `os_v3` with tracker `v3` | Limit |
|---|---|---|
| A1 | Detection recall of moving objects, 2 m | at least 0.80 |
| A2 | Clusters without a labelled partner, per frame | at most 0.5 |
| A3 | Range difference to the label, RMSE | at most 1.0 m |
| A4 | Azimuth difference to the label, RMSE | at most 5 degrees |
| A5 | MOTA of the tracker | at least 0.60 |
| A6 | Recall loss of the tracker if no frame arrives for 0.33 s every 5 s | at most 0.05 |

Reported without a limit: IDF1 (new), identity switches, fragments, the interval over recordings, every recording on its own, and version 0.2 on the same recordings.

## Hypotheses

- **H6** The new tracker has a higher MOTA than version 0.2 on the new recordings.
- **H7** Radial speed changes MOTA by less than 0.03: compared are no radial speed, radial speed in the update only, and in update and association.

## Uncertainty of the reference

The labels come from a camera method and have no stated accuracy, no time stamps and no velocity. What this means for the score: about 0.4 m in range and 2.7° in azimuth separate radar and labels on the old recordings, and it cannot be said which of the two is wrong. With a gate of 2 m this rarely decides a match. Unlabelled road users do.

```bash
python scripts/uw_extract.py --config configs/uw_benchmark_v3.json --split heldout
python scripts/run_uw_benchmark.py --config configs/uw_benchmark_v3.json --split heldout --out results/uw_v3_heldout.json
```
