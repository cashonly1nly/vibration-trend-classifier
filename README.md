# vibration-trend-classifier

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cashonly1nly/vibration-trend-classifier/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cashonly1nly/vibration-trend-classifier/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Vibration trend classification and onset estimation, for make.fun bounty `u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08` ($20 winner-takes-all; deadline 2026-12-06 14:00 UTC, no entry fee). Given an irregularly sampled vibration series, it labels the underlying trend — `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data` — and estimates when the baseline first departed.

## Approach

`main.py` (Python 3.13, standard library only) works in log space and is fully deterministic:

1. **Inactive floor readings** are separated from active readings by the largest gap in the sorted log values, guarded by tightness, time-overlap with active readings, and an absolute floor prior (the generator's floor sits near 0.02–0.16). This drives rules A (fewer than 15 active readings) and B (active span under 14 days).
2. **Isolated glitches** are removed when a reading deviates far from agreeing neighbours; glitches still count toward rules A/B.
3. The series is binned into 2-day windows and each bin's 70th percentile tracks the upper operating level, which is immune to cycle troughs and floor readings.
4. A departure is a sustained rise of the binned level above the early baseline. A level that returns most of the way to baseline is a `spike_recovery` (a restart transient right after a long gap is ignored instead); a lasting change is a `sustained_rise` when the level keeps climbing into the last third of the post-onset period, otherwise a `step_stable`. A short elevated tail at the very end (2–5 readings) is rule C `insufficient_data`, and any change that fails the confirmation minimums (≥6 readings spanning ≥10 days before onset, ≥7 spanning ≥14 days after) is `insufficient_data` too.
5. **Onset** is the midpoint between the last baseline reading and the first clearly elevated reading. A drift-adaptive slope detector on the binned levels places the search just past the departure, so a slowly drifting baseline does not trigger it early.

It passes 8/8 public examples (labels and onsets within the 4-day tolerance), plus edge cases: tiny/flat series, a lone glitch, a restart transient, a return to an earlier high regime, a tail-only departure, and a 30,000-reading series in ~0.2 s (cap 1.2 s per case).

## Run it

```sh
mkdir -p in out
# put one <id>.in JSON line per case into in/
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
# writes one <id>.out JSON line per case into out/
```

Each `.in` file holds one JSON line `{"timestamps": [...], "values": [...]}`; each `.out` file holds one JSON line `{"label": "...", "onset_time": <number or null>}`. No network, no randomness: two runs write byte-identical files.

---

<sub>Entered on [make.fun](https://make.fun/?ref=prprbmdv&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
