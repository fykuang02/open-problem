# Research log for PC-10961

- 2026-12-24 11:05:59 UTC  Read the problem page, contribution index and issue matches. No prior solution to this problem found. A direct short-time Taylor radius is too small for an oscillation. Compare growing open intervals with nested boundary errors, exploiting that the PXP-only terms two centers apart commute. Need a controlled thermodynamic signal and a separate bound on parent departure.

- 2026-12-24 11:18:36 UTC  A sharper boundary estimate is available for bare PXP. The difference made by adding the last center is proportional to the next exterior projector. The subsequent commutator with a flip has off-diagonal block norm bounded by that difference, so propagation after the initial step costs 1 rather than 2. Compare the deformation separately by growing two-center blocks.

- 2026-12-24 11:20:46 UTC  The 27-site calculation and a six-site integer commutator check bound the second bulk maximum below 0.300 while the first exceeds 0.354. The deformation at h=-0.02 crosses a 0.02 discrepancy by t=0.5. To disentangle a clock-rate change from waveform changes, evaluated the two-hole paths in the fourth-order coefficient. Left the late-time crossover open.

- 2026-12-24 11:20:57 UTC  Checked the pair grouping at the initial probe. For a right boundary the innermost pair must be (0,1) before (2,3), so the next pair has no distance-two overlap with the fixed left part. The six groups give the stated seventh-order bound.

## Independent check

At 2026-12-24T19:04:06+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-010961/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:09+08:00 to 2026-12-24T19:28:23+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
