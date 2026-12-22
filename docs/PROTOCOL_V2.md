# Second protocol: standing objects and computing time (simulation only)

Written and committed before the held-out seeds were used. The [first protocol](PROTOCOL_UW.md) and its result on recorded data stay as they are: **the tracking score missed its limit (0.598 instead of 0.60).**

**What this protocol cannot do.** It does not repeat the six criteria on new recordings. The archive with the recordings is behind a download limit of its host, and no other suitable recording was at hand. So everything below is simulation. It says that the method works if the radar behaves as assumed. It does not say that it works on a real radar.

## What changed

1. **OS-CFAR only at local peaks.** A detection must be a local peak anyway, so testing the peaks gives the same detections. The full map took most of the computing time.
2. **Slow background instead of the mean of each frame** (`background_time`). Subtracting the mean of one frame removes everything that stands still for 30 ms, also a person who has just stopped. The new background is an average over 10 s. **It needs a radar whose phase is stable from frame to frame.** If the chirps drift, walls appear as objects.
3. **One strong point is enough for an object** (`dbscan_min_samples = 1`). With a stricter threshold per point (8 looks, 1e-9), a slow object often gives one point only, and the old rule of two points dropped it.
4. 32-bit FFTs.

All of it is optional. The defaults are unchanged.

## Cases

Range, Doppler and antenna settings of the recorded data, 15 frames per second, 12 walls and posts, one person of 1 m² radar cross-section at 6 to 14 m. The first 3 s are not scored, then 5 s are. Settings: `configs/synthetic_v2.json`. Development seeds 0 to 4, **held-out seeds 5000 to 5019**.

| Case | |
|---|---|
| creeping | 0.02, 0.05, 0.1, 0.2 m/s |
| walking | 0.5, 1.0, 1.5 m/s |
| stops | walks at 1 m/s, stands still from second 3 on |
| stops, unstable phase | the same, and the phase of the radar moves by a random step of 5° (standard deviation) per frame |
| stops, weak | the same with 0.2 m² |
| standing from the start | never moves |

## Criteria for the new chain

| | Criterion | Threshold |
|---|---|---|
| R1 | cells in which the fast detector decides differently from the full map | 0 |
| R2 | computing time of the whole chain on the test laptop, one thread, 99th percentile | ≤ 33.3 ms, the frame period of the recordings |
| S1 | creeping: share of frames with a track within 1 m | ≥ 0.90 |
| S2 | stops: the same | ≥ 0.90 |
| S3 | stops with unstable phase, and with weak reflection | ≥ 0.80 each |
| S4 | walking: not worse than the old chain | yes |
| S5 | tracks without an object, per frame, in creeping, walking and stops | ≤ 0.20 each |

**R2 is not a real-time claim.** Reading the sensor, transfer and an operating system without guaranteed response times are not included.

**Known and accepted:** an object that stands still from the start is part of the background. The case is reported, there is no limit. The expected value is 0.

**Expected weakness:** on the development seeds the drifting phase gives about **10 false tracks per frame**, because the walls no longer cancel. S3 counts only whether the person is found (0.88), so it does not show this. In that case the slow background must stay off. Walking gives 0.15 false tracks per frame, close to the limit of 0.20, against 0.002 with the old chain: a walking person leaves a trace in the background.

```bash
python scripts/run_synthetic_v2.py --split heldout --out results/synthetic_v2_heldout.json
python scripts/run_synthetic_v2.py --timing --out results/timing_v2.json
```
