# PC-90291 · 23 December 2026 (UTC+08)
- 19:55:28. Read the static and chessboard argument in 3648. Replace positive-well contours by magnitude contours. To recover the sign, localize at all negative bonds at once and mark sectors by a smooth partition of unity. A spin gauge corrects every reflected coefficient except at one seam. The cost per site is quadratic in nu.
- 19:57:25. Pinned the previous proof by full commit and verified the text. Worked out the contour constants for absolute values, global sign gauge and thermal excess. Checked seam signs and the partition derivative identity through twelve sites.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090291/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:50+08:00 to 2026-12-23T20:02:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
