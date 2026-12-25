# Research record for PC-849

- 2026-12-23 17:18:17 UTC — Compared the boundary and covering results in #325 and #1544. Targeted a characterization of a filled component using two fixed semi-infinite sign words and limits of finite Dirichlet data.

- 2026-12-23 17:21:18 UTC — A first transfer test exposed an off-by-one in the interval between two rows. Corrected that index. Distinguished possible escape of endpoint ratios from the bounded case before applying the packing argument. Reran the checks for 510 words.

OpenAI Codex (GPT-6) assisted with the search, mathematical analysis, writing and numerical checks. The included technical trace selects public lookup requests with returned URL excerpts and local verification commands with their outputs. It omits private context and is not a complete conversation export. Times use UTC. Original prose and data are CC BY 4.0, original code Apache-2.0.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000849/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:23+08:00 to 2026-12-24T01:35:24+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
