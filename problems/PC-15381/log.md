# Research log · PC-15381

26 December 2026, UTC+8. Selected work record.

- 04:53–04:56. Compared the deterministic question with the random-gate, memory-matrix and perturbed dual-unitary results. Derived the two ordered increments on the string space.
- 04:59. Verified the tilt and the variance recurrence by independent physical-space conjugation and string-space matrices. Kept the commutator and allowed negative variance increments.
- 05:00–05:02. Tracked the variance decrease in the smoothing bound. Checked the truncation powers and the distinction between a right endpoint and a local probe.

## Reproduction record

The fourth-step variance increment was -0.267531. The ordered recurrence allows this sign. The width conclusion requires separate correlation bounds. Run `python -B -I -X utf8 check.py` in this directory. See [numerical and algebraic output](check_output.txt) and [selected tool records](trace/selected.jsonl).
