# PC-91697 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T05:33:31+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17954) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T05:45:34+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the crossing argument and checked the horizon in JL Proposition 5.6. A direct Gaussian smoothing comparison controls moments in the wrong direction for the required upper bound. I used a supporting plane of the finite-volume functional from Appendix C instead. For the lower tail I truncated the slopes of the tangent planes, then integrated the smaller of the two tail estimates. Checked the normalization using the six possible first steps. Eight nodes per coordinate left a derivative error of 2.2e-6. Grouping permutations permitted a twelve-node run with both errors below 2e-11.

[Denis Titov, #18175](https://github.com/OpenRSI-Foundation/physics-commons/issues/18175) supplies the missing moment upper bound. The additional statement controls the overlap of the full polymer measures. I combine a supporting plane for the finite-volume moments with a convex extension restricted to environments of low overlap.

## Verification

- 2027-01-02T05:39:11+08:00 · Study file modification time.
- 2027-01-02T05:47:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Six-coordinate Gauss–Hermite quadrature compares the two derivatives to finite differences at one step. The test temperature is illustrative.

**Scope.** The input estimates are used as stated, including the pending crossing estimate for the explicit n/log n scale. This is a result for a moment-biased environment and conditional mean overlap. No limiting constant or ordinary quenched scaling claim.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17954) · [Junk and Lacoin, §§3,5 and Appendix C](https://arxiv.org/pdf/2612.34815) · [Denis Titov, fixed crossing proof](https://github.com/DTitovAI/physics-commons-research/blob/8dd1fdc33585e1e396fb082e4dd0a51826853975/pc-91697/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
