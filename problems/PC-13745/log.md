# PC-13745 · 23 December 2026 (UTC+08)
- 19:13:15. Read the finite-volume twisted determinant in 1101.0844 and the density identity in 1206.2630. Work on a fixed small twist circle to avoid differentiating a thermodynamic approximation at zero. Saturate the positive sum rule with finitely many edge pairs and keep their splitting at times of order length squared.
- 19:15:29. Proved an all-excitation finite-size gap by monotone interpolation. Combined fixed-circle overlap ratios with the first spectral sum rule and retained the second-order phases. Checked three repulsions and four sizes.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013745/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:02+08:00 to 2026-12-23T19:20:07+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
