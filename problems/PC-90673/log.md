# PC-90673 · 23 December 2026 (UTC+08)
- 20:39:29. At positive temperature, use a sum of thermal adjoint local commutators to get uniform force variance from a single density transition. High frequencies can be removed by a finite moment. Goal is a strictly extensive optical deficit with explicit temperature dependence, plus a tracial certificate at the proposed point.
- 20:43:54. Computed the adjoint for a local density commutator in the Gibbs inner product. This turns a lower bound on a short transition into an extensive force fluctuation. Double commutator moments keep that weight away from zero in the stated order of limits. The independent integer residual at range eleven is below 99/500.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090673/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:12+08:00 to 2026-12-23T20:48:24+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
