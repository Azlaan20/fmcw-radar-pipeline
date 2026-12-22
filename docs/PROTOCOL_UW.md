# Protocol: measured-data evaluation on the UW raw-ADC recordings

Written and committed on 22 December 2026, before any frame of the held-out recordings was processed.
Configuration: `configs/uw_benchmark.json`. The held-out split is scored once. Its result stays, whatever it is.

## Split

| Split | Recording days | Recordings | Use |
|---|---|---|---|
| Development | 9 April, 30 April 2019 | bms1000, cms1000, css1000, pms1000, mlms000 | channel phases, CFAR and cluster settings, tracker settings |
| Held-out | 9 May, 29 May 2019 | mlms003, pbms004, bcms000, pbms007, mlms006 | final score only |

No recording day occurs in both. Known remaining dependence: same sensor, same campus, same label method.
Before the freeze the held-out files were only downloaded and checksummed. A public README of another project that uses
the same dataset was read while the dataset was being chosen. It reports results on the May recordings. No setting was taken from it.

## Reference

Labels are bounding-box centres from a camera method. They are **not** surveyed positions. The dataset gives no accuracy. Differences
between radar and label therefore contain label errors, the offset between a car's centre and its nearest surface, and timing errors.
Velocity is not labelled. Speeds are central differences of label positions over 11 frames, an inferred quantity.
Some road users may be unlabelled, so estimates without partner are an upper bound for false alarms.

## Definitions

- Region: 1 to 25 m, azimuth within +/- 50 degrees. Objects and estimates outside are ignored.
- Scored objects: label speed above 0.5 m/s. Slower ones are reported separately, and an estimate on them is not a false alarm.
- Match: one to one, distance at most 2.0 m. Recall is also given for 1.0 m and 3.0 m.
- Intervals: percentile bootstrap over recordings (2000 draws). With five recordings they are rough.
- OSPA with cut-off 5 m and order 2, for frames with a moving object or a track.

## Hypotheses

| | Hypothesis | Development result |
|---|---|---|
| H1 | With the original settings, OS-CFAR finds more moving objects than CA-CFAR | 0.82 against 0.74 |
| H2 | The tuned clustering radius (1.5 m instead of 2.6 m) raises F1 of the OS detector | 0.853 against 0.841 |
| H3 | The tuned tracker reaches a higher MOTA than the original tracker on the same detections | 0.77 against 0.68 |
| H4 | Fusing Doppler in the tracker changes MOTA by less than 0.03 (no practical gain) | +0.016 |
| H5 | With TDM correction the azimuth follows a TDM-free estimate with a smaller speed slope than without it | true in 2 of 3 recordings |

## Acceptance thresholds for the primary configuration (`os_tuned` with `doppler_ekf_tuned`)

| | Quantity | Threshold |
|---|---|---|
| A1 | Detection recall of moving objects, 2 m | at least 0.80 |
| A2 | Clusters without a labelled partner, per frame | at most 0.5 |
| A3 | Range difference to the label, RMSE | at most 1.0 m |
| A4 | Azimuth difference to the label, RMSE | at most 5 degrees |
| A5 | MOTA of the tracker | at least 0.60 |
| A6 | Recall loss of the tracker if no frame arrives for 0.33 s every 5 s | at most 0.05 |

## Not validated by this evaluation

Absolute radar cross-section and the radar equation, detection probability at a known signal-to-noise ratio, elevation, ranges beyond
25 m, rain or night, a moving platform, and radial velocity accuracy (no reference).
