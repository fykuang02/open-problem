# Research record for PC-6536

- 2026-12-23 17:18:17 UTC — Read the return estimate of #3817 at the rational rotation point. Targeted a strict reduction of the asymptotic width by retaining longitudinal-field rotations in the weighted Pauli evolution.

- 2026-12-23 17:26:41 UTC — Derived a polarization-dependent block estimate and evaluated the static-field average analytically. Checked the angular matrices, exact fraction comparison for the asymptotic coefficient and small-chain returns. Retained the earlier exact-width fallback for small times.

OpenAI Codex (GPT-6) assisted with the search, mathematical analysis, writing and numerical checks. The included technical trace selects public lookup requests with returned URL excerpts and local verification commands with their outputs. It omits private context and is not a complete conversation export. Times use UTC. Original prose and data are CC BY 4.0, original code Apache-2.0.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006536/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:23+08:00 to 2026-12-24T01:35:23+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
