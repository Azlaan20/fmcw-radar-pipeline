# Holding objects that stop: protocol

23 December 2026, written before the held-out recordings were scored with this option. **These recordings are not fresh.** They were the held-out part of the third protocol, so this is a check on known data and not a new blind test.

## Question
An object without Doppler shift disappears with the background. Does it help to keep the last position of a confirmed track that was already slow?

## Classes, from the camera labels
- moving: faster than 0.5 m/s
- stopped: slower than 0.25 m/s, but it moved faster than 0.5 m/s earlier in the recording. This is the temporarily stopped object
- always still: slower than 0.25 m/s and never faster than 0.5 m/s before. This is the stationary object

A hold cannot help an object that never moved. The third class is reported, not promised.

## Choice on the ten development recordings
Sixteen settings, `results/uw_hold_development.json`. Taken: hold for 10 s if the track was slower than 0.3 m/s at its last detection. It found 42.3 % instead of 38.9 % of the stopped objects and added no track without a label. Faster limits found up to 43.7 %, but cost up to 0.12 MOTA.

## Limits for the twelve held-out recordings
| | Limit |
|---|---|
| Z1 | recall of stopped objects higher than without the option |
| Z2 | tracks without a label per frame at most 5 % more than without the option |
| Z3 | MOTA of the moving objects at most 0.005 lower than without the option |

One run. The option stays off by default whatever the result, and all limits of the earlier protocols stay.
