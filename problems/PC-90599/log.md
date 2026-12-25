# PC-90599 · 23 December 2026 (UTC+08)
- 19:50:24. Read 5154 and 5298. Improve the entangled endpoint and give a common explicit ring size by proving an edge-removal ratio estimate for the renewal step law. Use noncrossing diagram traces with integer weights, including the winding insertion, instead of diagonalization.
- 19:55:29. Finite calculation through 11 sites and degree 68. Tightened the normalized renewal estimate and used the larger fully occupied bound on the torus. Rejected 0.6986253. The final endpoint 0.698627 works from size twelve up and four independent finite orbit calculations cover 4, 6, 8 and 10.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090599/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:51+08:00 to 2026-12-23T20:02:57+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
