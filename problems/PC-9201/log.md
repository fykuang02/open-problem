# PC-9201 · Research log

26 December 2026, UTC+8. Selected research record.

- 04:52–04:54. Read the problem, Michailidis et al. including Appendix D.1 and Izotova's slow-mode definitions. Identified the three rounded source tuples and the field convention.
- 04:57–04:59. Checked the actual energies of the rounded states, adjusted the polar angle to match and evaluated the single-bond entropy derivative. Computed the doubled Pauli-word Gram matrices and added an integer certificate on the odd sector.
- 04:59–05:01. Verified an energy bracket by interval arithmetic. Separated the conjugation obstruction from the two source examples and from any claim about late-time velocity.

## Reproduction record

The odd-sector integer test cleared 0.85. The smallest numerical frequency in this sector is about 0.86177. Clarified that modes come from a restricted quadratic form. Run `python -B -I -X utf8 check.py` in this directory. See [numerical and algebraic output](check_output.txt) and [selected tool records](trace/selected.jsonl).
