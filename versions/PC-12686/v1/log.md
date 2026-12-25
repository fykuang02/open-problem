# PC-12686 working log · 24 December 2026, UTC+08

* 01:40–01:44. Read the admissibility challenge, two existing answers and the pinned proof of #4476. Global commutant conditions leave approximate symmetries possible. Investigated a spectral condition on the Gibbs state that is sensitive to such bottlenecks.
* 01:53–01:55. Consulted the equilibrium and thermalization papers, Temme and arXiv:2510.07267. A longest-progression condition is already known. Kept track of both missing ranks with their actual Gibbs masses instead. Applied the absolute-value contraction to a doubled Hermitian observable. Test an exponentially long binary ladder embedded among independent nonbinary levels to separate the weighted condition from a longest-progression bound.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012686/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:50+08:00 to 2026-12-24T02:05:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
