# Reproducibility

Tested with Python 3.11 and 3.12 on Ubuntu (CI) and 3.11 on Windows 11.

```bash
git clone https://github.com/Azlaan20/fmcw-radar-pipeline.git
cd fmcw-radar-pipeline
pip install -r requirements-lock.txt && pip install --no-deps -e .   # exact versions
pytest -q
```

## Synthetic results

```bash
python scripts/run_experiments.py --out out
python scripts/check_results.py out/results.json docs/figures/results.json --rel 0.02 --abs 0.002
```

CI runs exactly this comparison on every pull request.

## Measured results

Needs about 5 GB of disk space and no GPU. CI does not run this part. It only runs the tests on three measured frames.

| Step | Command | Time on the test laptop |
|---|---|---|
| Download | `python scripts/download_uw.py --data-dir data/uw` | depends on the connection |
| Peaks, both splits | `python scripts/uw_extract.py --split development` and `--split heldout` | a few minutes, 5 processes |
| Peaks without MTI | the same with `--keep-static --step 5` | about a minute |
| Score | `python scripts/run_uw_benchmark.py --split heldout --out out/uw_heldout.json` | about a minute |
| Compare | `python scripts/check_results.py out/uw_heldout.json results/uw_heldout.json` | - |
| Angle check | `python scripts/uw_calibration.py --split heldout --out out/uw_calibration_heldout.json` | about a minute |
| False alarms and timing | `python scripts/uw_checks.py --out out/uw_checks.json` | about a minute |
| Figures | `python scripts/plot_uw.py --out docs/figures/measured` | about a minute |

Random parts are the bootstrap and the synthetic noise tests. Their seeds are fixed in the scripts.
Rerunning reproduces the stored result. It is not a new held-out test: these recordings have now been seen.

## Second protocol: standing objects and time

No download, about an hour with 5 processes. Do the timing on an otherwise idle computer.

```bash
python scripts/freeze.py                                                   # present files; for this protocol use its tag
python scripts/run_synthetic_v2.py --split heldout --out out/v2.json
python scripts/check_results.py out/v2.json results/synthetic_v2_heldout.json --rel 0.02 --abs 0.002
python scripts/run_synthetic_v2.py --timing --out out/timing.json
```

## Third protocol: twelve new recordings

```bash
python scripts/uw_extract.py --config configs/uw_benchmark_v3.json --split heldout
python scripts/run_uw_benchmark.py --config configs/uw_benchmark_v3.json --split heldout --out out/uw_v3.json
python scripts/check_results.py out/uw_v3.json results/uw_v3_heldout.json
python scripts/build_replay.py                                             # results/replay.json, for the demo
```

## Holding stopped objects

After the peaks of both splits are there:

```bash
python scripts/uw_hold.py --split development --out out/uw_hold_development.json
python scripts/uw_hold.py --split heldout --hold 10 0.3 --out out/uw_hold_heldout.json
```

## Troubleshooting

- *`... not found; run scripts/download_uw.py first`*: the data is in another folder, use `--data-dir`.
- *Checksum mismatch*: delete the named file and start the download again.
- *The download stops with an HTTP error*: the host limits popular files. Try again later, finished recordings are kept.
- *Memory*: reduce `--workers`. One process needs about 0.5 GB.
