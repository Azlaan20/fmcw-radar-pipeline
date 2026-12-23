# Datasets

## Measured: UW raw ADC data of a 77 GHz radar

| | |
|---|---|
| Publisher | X. Gao, Y. Luo, G. Xing, S. Roy, H. Liu, University of Washington |
| Title | Raw ADC Data of 77GHz MMWave radar for Automotive Object Detection, IEEE DataPort, 2022 |
| Identifier | [doi:10.21227/xm40-jx59](https://doi.org/10.21227/xm40-jx59) |
| Source used | public link of the authors in their GitHub repository, archive `Automotive.zip`, 15,798,165,115 bytes, downloaded 22 December 2026 |
| Licence | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), redistribution allowed with attribution |
| Used here | all 22 recordings with radar raw data, radar and label files only: 10 in the first protocol, 12 new ones in the third |
| Checksums | SHA-256 and size per recording in [`configs/uw_manifest.json`](../configs/uw_manifest.json); every member also keeps the CRC-32 of the original archive |
| Version | the dataset has no version number; the archive size and the checksums identify the copy |

**Sensor.** TI AWR1843, TDM-MIMO with 2 transmitters and 4 receivers, on a parked vehicle. Settings from the dataset's own
configuration file:

| Quantity | Value | Derived quantity | Value |
|---|---|---|---|
| Start frequency | 77 GHz | Range resolution | 0.223 m |
| Slope | 21 MHz/µs | Largest range | 28.5 m |
| ADC rate, samples | 4 MHz (complex), 128 | Velocity resolution | 0.064 m/s |
| Chirp period, chirps per transmitter | 60 µs, 255 | Unambiguous velocity | ±8.1 m/s |
| Frame rate | 30 Hz | Virtual channels | 8, spacing λ/2 |

**Recorded variables.** `adcData`, complex, axes (sample, chirp, receiver, transmitter), no physical unit (ADC counts). Labels per frame:
identity, class, x, y, width, length in metres. x points right, y points along boresight.

**Reference.** The labels come from a camera method (detection and monocular position estimate) by the dataset authors.
They are not surveyed, and the dataset states no accuracy. This limits every comparison: a position difference contains the radar
error, the label error, and the offset between an object's centre and its nearest reflecting surface.

**Missing or limited**

- No time stamps. Time is the frame number divided by 30 Hz.
- No velocity reference. Label speeds in this project are differences of label positions, an inferred quantity.
- No antenna phase calibration. It is estimated from the development recordings, see [METHODOLOGY.md](METHODOLOGY.md).
- No radar cross-section and no signal-to-noise reference, so the radar equation is not checked.
- The labels can miss road users. An unmatched radar object is therefore only an upper bound for a false alarm.
- Parked sensor, daylight, one campus, objects up to about 25 m.

**Privacy.** The archive also has camera images that show members of the public. `scripts/download_uw.py` does not download them.

```bash
python scripts/download_uw.py --data-dir data/uw                    # about 10.3 GB for all 22 recordings, resumable, checks SHA-256. Fewer: --recordings NAME ...
python scripts/download_uw.py --data-dir data/uw --verify-only
python scripts/uw_extract.py --data-dir data/uw --out data/uw_peaks --split development
python scripts/uw_extract.py --data-dir data/uw --out data/uw_peaks --split heldout
```

`tests/fixtures/uw_pms1000_3frames.zip` (1.4 MB) holds three unmodified radar frames of one development recording, for the tests.

**Why this dataset.** It is one of few public automotive sets that start at the ADC samples, so the FFTs, CFAR and angle estimation
all run on measured data. Sets that start at point clouds or finished range-Doppler maps would have left those stages untested.
Another public project also evaluates this dataset. Its README was read during the selection. No code or setting was taken from it.

## Synthetic

`radarpipe.simulate` creates scenes with exact truth from a random seed. The original results in
[`docs/figures/results.json`](figures/results.json) use only this source.
