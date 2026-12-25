# PC-3088 · 23 December 2026 (UTC+08)
- 20:39:26. Develop a two-sided, finite-window version of the current-string criterion in 4378. Compare sharp-time second moments with the variational resolvent using separated scales. Look for necessary mass inequalities, including anomalous scaling, without a regular-variation assumption.
- 20:48:30. Proved two-sided bounds by comparing the sharp kernel to resolvents at successive scales, and used the inverse resistance estimates for necessity. Computed eight exact coefficients in the SU(2) chain. The eighth vector contains 4,129,948 Pauli terms. Rounded output is a pair of rigorous inequalities, including short-time lower bounds.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003088/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:01+08:00 to 2026-12-23T20:50:32+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
