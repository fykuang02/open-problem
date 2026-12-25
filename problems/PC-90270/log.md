# PC-90270 research log

Selected research events recorded in UTC. [Tool trace](trace/events.jsonl) includes queries, URL excerpts and command outputs with local paths removed. Web excerpts can include search hits and unsuccessful lookups. The manuscript identifies the sources used in the proof. Intermediate runs can refer to working versions. Only check.py is needed to reproduce the final output.

2026-12-23 17:41:49 UTC — Read Zhang and Cui's parallel-path certificate #2678. Inspected nonuniform masses in the path and the two-terminal sign formula.

2026-12-23 17:56:55 UTC — Read recent #5591 on uniform finite enumeration and the earlier spectral obstruction of #2678, including its polynomial basis. A tighter obstruction may be obtained by interpolating entire signed Laplace witnesses as the return mean varies. The error in the time inequality is quadratic in knot spacing, while the Laplace inequality is exact under interpolation. Began independent coefficient searches.

2026-12-23 17:59:22 UTC — With k=0.0012, trial degree-116 Laguerre minorants looked viable on the sampled mesh, but four rows failed the exact Bernstein test. A finer independent scan located small positive time residuals near 0.17 to 0.21. Refined the exchange search with an 86001-point time mesh. The integer proof never relies on its resolution.

2026-12-23 18:00:46 UTC — Dense exchange replaced the four rejected rows. The final standalone rational certificate passed the two transform inequalities, the time inequality on the entire half-line, all bridges and the terminal extension. This proves positivity through A=14.83.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090270/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:51+08:00 to 2026-12-24T02:05:55+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
