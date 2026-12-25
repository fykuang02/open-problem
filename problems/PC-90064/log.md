# PC-90064 research log

Selected work entries with UTC timestamps. The [tool record](trace/events.jsonl) includes web queries with selected links and local command outputs. Early attempts can differ from the final version. Only check.py is needed to reproduce the final diagnostics.

2026-12-23 19:58:11 UTC — Compared Chen #1111 Sections 2–3 with the all-window CP counterexample in the Hexagon preprint. Distinguish pairwise rank-one transfer from joint incoming rank one. Use complete positivity of a finite dictionary of cone vectors, including the generator factors, and lift the canonical space isometrically rather than require an orthogonal change of basis. Test necessity by a bipartite edge incidence example.

2026-12-23 19:59:21 UTC — Incidence matrices for K(m,m) at m=2,3,5,9 gave the predicted sampled span 4m−1 in each case. The span and dilation tests passed. The CP dictionary minimum lower bound uses nonnegative lifts of cone vectors in every exact equilibrium.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090064/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:53+08:00 to 2026-12-24T04:09:53+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
