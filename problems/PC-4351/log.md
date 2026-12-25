- 2026-12-24T05:57:40.0315445+08:00 Read Titov #849 proof and #2568, opened Delacrétaz and Qi et al. Question after their sufficient sign condition is whether early onset forces identifiable negative noise outside a microscopic transient. Explore inverse Kubo multiplier (bω/2)coth(bω/2) and a window separated from t=0.
- 2026-12-24T05:58:12.4760102+08:00 A direct pointwise fractional derivative has singularities and uncontrolled short-time moments. Integrate the inverse response on [s,2s] instead. The resulting log-sinh kernel has one sign change. The Mellin comparison at p=1/2 should propagate to all larger exponents. Retain a short-time term explicitly and test a separate static sufficient condition via a positive-definite time window.
- 2026-12-24T05:58:58.5358181+08:00 Use the odd exponential expansion of the inverse integrated kernel to handle its nondecaying constant. Run rational margin checks and independently compare the Gaussian time and frequency formulas with python -I -B -X utf8 check.py.
- 2026-12-24T06:00:03.0572246+08:00 The rational margins exceed 0.38 and 0.56, the early loss is below 0.243. Gaussian checks at b=5 and b=100 agree within 0.001. Added a two-point example separating window and weighted-sign conditions, without inferring a microscopic realization.
- 2026-12-24T06:08:48.8913748+08:00 Pinned the time-kernel reference to the checked equation number (78c).

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004351/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:54+08:00 to 2026-12-24T06:10:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
