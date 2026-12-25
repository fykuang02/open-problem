# PC-14073 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

20:26  Review the conditional scar normal form of #3096. Investigate exact stability near the ordered and polar minima without a small-divisor hypothesis.
20:29:56  Bound the exact Hamiltonian by block spins and use a spectral barrier in signed magnetization. Smooth cutoffs with a fixed number of magnetization steps allow an operator norm iteration without counting low eigenvectors.
20:31:06  The compressed barrier gap and polar bound passed direct matrix checks. Rechecked the signed-branch commutator estimate on the entire low spectral subspace. No orbital phase tracking is claimed.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014073/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:24+08:00 to 2026-12-23T20:48:24+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
