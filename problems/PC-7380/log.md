# PC-7380 research log

Selected work entries with UTC timestamps. The [tool record](trace/events.jsonl) includes web queries with selected links and local command outputs. Early attempts can differ from the final version. Only check.py is needed to reproduce the final diagnostics.

2026-12-23 19:55:17 UTC — Checked the point-source coupling in arXiv:2601.07816 and the finite-hole routing argument in #5865 on PC-7379. Instead of shifting the whole source, compare two locations of a single added particle by switching one of many stack arrows. A null arrow permits adjacent vertices. A spatial average absorbs the insertion into a Poisson law in the high-activity case.

2026-12-23 19:56:40 UTC — An unconditional Poisson comparison uses the second moment of the planted-count likelihood ratio. This avoids requiring the open critical-activity conjecture in the common cylinder bound. Verified the local stack identities, the binomial TV inequalities and hole thresholds.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007380/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:52+08:00 to 2026-12-24T04:09:53+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
