# PC-15157 · Research log

Selected record on 26 December 2026, UTC+8.

- 04:52–04:53. Checked the statement and the harmonic hard-rod literature, including the earlier power-series requirement. Chose to analyze real analyticity only in the strictly allowed region.
- 04:53–04:55. Compared the two nearby orders of three impacts at the corner of the relative wedge. Computed the first nonzero transverse mismatch. The first-order effect cancels, so the second-order calculation is essential.
- 04:55–04:56. Recomputed the mismatch via symbolic harmonic flights in the original frame and checked the physical orders at offsets of opposite signs. Both checks succeeded.
- 04:56–04:57. Used a transverse free-return arc to fix the integration constants. Checked that the center phase changes only at order three in the branch comparison and described the distinction between smooth flatness and analytic propagation.

## Reproduction record

The two physical itineraries exchange at zero offset. The quadratic transverse term is nonzero. The argument for smooth functions stops at infinite-order flatness. Run `python -B -I -X utf8 check.py` in this directory. See [numerical and algebraic output](check_output.txt) and [selected tool records](trace/selected.jsonl).
