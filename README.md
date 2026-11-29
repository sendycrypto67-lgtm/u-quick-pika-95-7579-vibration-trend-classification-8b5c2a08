[![Bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/sendycrypto67-lgtm/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/sendycrypto67-lgtm/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
[u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, winner take all, free entry).

## What it does

`main.py` (Python 3.13, standard library only) reads an irregularly
sampled vibration series — `timestamps` in elapsed days and `values` as
positive amplitudes — from a `.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) and writes a single JSON line
`{"label": ..., "onset_time": ...}` to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

It classifies the series into one of five labels and, for a change,
estimates when the baseline first departed:

- `sustained_rise` — the baseline keeps rising through the end
  (linear, accelerating, two-stage, or slowing).
- `step_stable` — the baseline moves to a persistent higher plateau,
  abruptly, across an inactive period, or along a finite ramp.
- `spike_recovery` — a genuine multi-reading, multi-day elevation that
  peaks and then recovers toward the earlier baseline.
- `no_change` — the baseline stays essentially unchanged; temporary
  effects alone do not count.
- `insufficient_data` — fewer than 15 active readings, an active span
  under 14 days, or a clear upward departure only at the very end
  (rules A, B, and C of the bounty).

## How it works

All analysis runs in log10 amplitude, where multiplicative changes are
additive:

1. **Active vs floor split.** Inactive periods log low floor readings.
   The split uses the largest log10 gap (at least 0.3 decades) whose
   low side tops out below 0.2, falling back to an absolute threshold
   of 0.2.
2. **Glitches.** An isolated floor reading inside an active stretch
   (no other floor reading within 7 days, at least 4 active readings
   nearby) counts for counts and spans but not for levels.
3. **Noise.** The noise scale comes from the median absolute deviation
   of successive log differences; the change threshold is
   `max(0.055, 2.5 * sigma)`.
4. **Spike first.** A mid-series peak (3-day forward median) that sits
   at least 14 days before the end and recovers toward the baseline,
   with at least 4 readings clearly elevated within a week of onset,
   is a spike. A restart transient that decays within 5 days is not.
5. **Lasting change.** The end-minus-baseline shift picks the best
   21-day split; the onset comes from a fraction-of-change crossing
   with a no-decay check, refined by a robust tangent extrapolation
   for rises and a midpoint crossing for steps. Rise vs step is
   decided by comparing the level in the first and last thirds after
   onset. Confirmation requires at least 6 readings spanning 10 days
   before onset and at least 7 spanning 14 days after, plus a clear
   level separation.
6. **Rule C.** A clear upward departure only at the very end (2–5
   elevated readings, under 7 days of tail) is insufficient data.

The program is deterministic (same input gives byte-identical output)
and runs a 30,000-reading series in under half a second, well inside
the 1.2-second cap per case.

## Testing

- All 8 public dev examples pass the reference checker
  (`examples/reference/checker/main.ts`): 8/8, with onsets within
  0.1 days of the reference for the four change cases.
- Validated on 400 synthetic series (100 per seed, 4 seeds) generated
  to mimic the dev data — inactive floor blocks, restart transients,
  recurring operating levels, isolated glitches, daily/weekly cycles,
  heavy-tailed correlated noise, gaps of days to weeks, and an end
  burst — scoring about 70/100 overall (insufficient_data ~19/20,
  no_change ~17/20, step ~15/20, spike ~15/20, rise ~5/20; slow
  two-stage rises whose first stage hides inside the noise are the
  known weak spot).
- Determinism verified by running the 8 dev cases twice and diffing
  the outputs (byte-identical).
- Negative tests: malformed JSON, truncated input, mismatched array
  lengths, fewer than 4 readings, and a non-positive value all yield
  a valid `insufficient_data` answer instead of crashing.

## License

MIT. See [LICENSE](LICENSE).
