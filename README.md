# Vibration Trend Classification and Onset Estimation

`main.py` (Python 3.13, standard library only) reads one JSON line
`{"timestamps": [...], "values": [...]}` per `.in` file in
`MAKEFUN_INPUT_DIR` and writes `{"label": ..., "onset_time": ...}` per
`.out` file in `MAKEFUN_OUTPUT_DIR` with the same stem.

Method, in brief:

- Separate low inactive-floor readings from active readings with a
  log-space Otsu split (only when the gap and cluster separation are
  clear); rules A/B (`<15` active readings, active span `<14` days)
  then take precedence over any shape.
- Remove isolated glitches with a running median (width 5).
- Baseline = median of the first 20 cleaned active readings; a
  departure needs the cleaned value above baseline + `max(15% of
  baseline, 3x MAD)` with a persistent next-12 median, then walk back
  to the start of the rise for the onset.
- Classify the post-onset segment: recovery toward baseline =
  `spike_recovery`, a late level clearly above the early post-onset
  level = `sustained_rise`, otherwise `step_stable`.
- Rule C: an elevated tail of 2-5 readings only at the very end, with
  the last active time under 7 days past the midpoint between the last
  pre-departure active time and the first tail time, is
  `insufficient_data` (unless it is a decaying restart transient or a
  return to an earlier high regime); otherwise `no_change`.
