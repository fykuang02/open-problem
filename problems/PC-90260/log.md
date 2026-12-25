# PC-90260 · 23 December 2026 (UTC+08)
- 19:06:54. Read the proposal and issue 2626. Use a matrix-unit projection when the seen set first reaches k+1 sites. Extra occupied spectator sites cost no visits at this order and seed the second energy copy. A bounded imaginary-time perturbation at the two ends can transfer the spectral tail to the line.
- 19:08:42. Taking the even sublattice doubles the first-stage length cost. Contract the full interval to majorize the post-projection forest. Reflection antisymmetrization controls the complement. Verified the matrix channel against all growth permutations through three visits.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090260/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:02+08:00 to 2026-12-23T19:20:03+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
