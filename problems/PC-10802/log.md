# PC-10802 working log · 24 December 2026, UTC+08

* 01:39–01:44. Checked #2623 and its review. Read the pinned few-particle result, the finite-time equilibration paper and the newer correlation criterion. A fixed infinite-temperature autocorrelation test alone would duplicate a known comparison.
* 01:44–01:51. Considered constrained fronts and history walks. An entirely independent clock leaves an ambiguity about interactions. Kept a long boundary channel coupled at its far end to a positive density of interacting two-level intervals. This led to a size-independent half-line estimate, restarted before the far-end term is felt.
* 01:51. Checked the mixed third trace moment by finite enumeration and read the Hamiltonian cellular automaton and domain-wall references. The test also checks the effective sector against actual spin flips.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010802/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:50+08:00 to 2026-12-24T02:05:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
