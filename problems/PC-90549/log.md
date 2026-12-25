# PC-90549 research log

Selected research events recorded in UTC. [Tool trace](trace/events.jsonl) includes queries, URL excerpts and command outputs with local paths removed. Web excerpts can include search hits and unsuccessful lookups. The manuscript identifies the sources used in the proof. Intermediate runs can refer to working versions. Only check.py is needed to reproduce the final output.

2026-12-23 17:41:49 UTC — Compared Qian and Yu's strictly longer horizon in #5400 with the subsequently posted short-time obstruction #5557. At the equality endpoint the usual compact Fourier weight is impossible. The near-zero Hermite samples form quadratic clusters with opposite parities separated. Expand the singular cross kernel about cluster centers, preserving the antisymmetric leading term, and control it by a discrete Hilbert transform.

2026-12-23 17:43:37 UTC — Direct time-order checks caught a sign in the earlier prefix term. Subtracting prefixes uses the positive frequency k. Updated the text and test. All 45 time-order checks and the finite interpolation diagnostics passed. The norm estimate uses only the magnitude of this factor.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090549/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:54+08:00 to 2026-12-24T02:05:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
