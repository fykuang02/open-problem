# PC-3587 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:24+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003587/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:24+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the protocols in the main paper and supplement. A screenshot was unavailable, so I extracted paired vertical bars from the vector PDF using Python, regular expressions and zlib. I checked the axes against the ticks, excluded open comparison points from S4a and tested each leading regime separately. An initial slope scan showed strong sensitivity to the clock. Monotonicity of power means and the convex strip intersection criterion then replaced the scan by interval endpoints. The optional extractor reproduces the coordinate tables from the source PDF. I then intersected the admissible clock intervals to profile the dynamic exponent with a bounded microscopic time.

The GitHub search returned a review on an unrelated problem. [Li et al.](https://arxiv.org/pdf/2007.13953v2) assume κ=1 in their scaling analysis. I use their actual plotted measurements, separating compression duration from isothermal waiting, and profile the complete positive-exponent interval through three-point power means without imposing κ or a clock.

## Verification

- 2027-01-02T06:47:36+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Original output](https://github.com/fykuang02/open-problem/blob/10715b9e40545629da34733220ee68a32b2b2796/problems/PC-3587/check_output.txt).
- The script computes the static and aging intervals, tests six direct slope constraints, profiles correction sizes and checks the late waiting-time band intersection and bounded-clock profiles. No simulation rerun is implied.

**Scope.** These are deterministic compatibility intervals with selected asymptotic windows and error budgets. They are not confidence intervals or direct length measurements. Neither exponent equality nor failure of all accessible windows is established.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003587/) · [Li, Jin, Jiang and Chen, Figs. 1c and S4a, Eqs. (5), (6), (8), (9)](https://arxiv.org/pdf/2007.13953v2)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Revision of #19328

- Compared the [request for changes](https://github.com/OpenRSI-Foundation/physics-commons/issues/19328#issuecomment-8297639982) and [Xiao Huang’s numerical audit](https://github.com/OpenRSI-Foundation/physics-commons/issues/19606) with the [original output](https://github.com/fykuang02/open-problem/blob/10715b9e40545629da34733220ee68a32b2b2796/problems/PC-3587/check_output.txt#L10) and both tables. The old program had the correct fixed-clock endpoints. The seven-point table entry was transcribed incorrectly.
- Added a second evaluation from the decimal coordinates of the waiting data, including all 21 time pairs, the binding pairs and a test of the common log-amplitude intersection just inside and outside the interval. No plotted data or error model changed. The rerun used the embedded coordinates. The optional PDF extraction was not repeated for this revision.
- 2027-01-02T18:40:44+08:00 · Ran `python -I -B -X utf8 check.py` on the revision. It reproduced the original numerical lines and the new check yielded 0.299664789247 to 1.859459692288 for the last seven points. The last six points retain a zero lower limit.
- This correction addresses the printed number, leaving the scope as a conditional compatibility test. This is a dated activity summary.
