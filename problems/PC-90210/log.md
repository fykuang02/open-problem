# PC-90210 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

19:42  Inspect the local Pauli transport method and the current residual of #3644.
19:53:20  Use reversal-odd even-Y trial words and integer final residuals. First test the full 11-site subspace by a direct compressed incidence map, keeping rows through length 12.
19:56:31  The length-11 space gave a residual quotient near 0.25573. Extending to length 12 with a Z endpoint attained 0.24516 or better after 225 iterations. Use exact integer residual verification, without requiring optimizer convergence.
20:00:37  Final integer recomputation verified strict quotients below 0.2452 and 0.93. The angular correction uses reality to remove the linear residual loss, with the explicit positive window |q|<=0.006.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090210/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:51+08:00 to 2026-12-23T20:04:44+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
