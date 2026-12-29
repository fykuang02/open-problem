# PC-3636 · research log

Local time with UTC offset. Summarized research events, excluding private material.
- 2026-12-30T03:30:32+08:00  Reviewed the official problem statement and all-status GitHub query for PC-3636. Compared the accepted claims and reviewer limitations. Checked literature leads via web search including 2405.15848.
- 2026-12-30T03:31:10+08:00  Section 7 of #7878 leaves the coverage of the four real nome intervals numerical. Use the j-invariant pole orders of the given Tate family and degeneration of the distinguished torsion point to decide the cusps.
- 2026-12-30T03:32:21+08:00  Calculated the cusp orders from the Gaussian-cancelled theta factors. Tested the two shifted formulas and all four endpoint asymptotics numerically.
- 2026-12-30T03:32:31+08:00  At t=0.03 the last ratio differed by 2.83e-5, as expected for its slower square-root correction. Moved to t=0.02 while preserving the 1e-6 check; raised working precision for cancellation.
- 2026-12-30T03:33:13+08:00  The exact orbit count gives one simple pole. Wrote the modular proof, separated the coupling dictionary from transfer-matrix claims, and checked the small-t exponential scales via the four cusp matrices.
