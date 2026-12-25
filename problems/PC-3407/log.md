# PC-3407 research log

Selected work entries with UTC timestamps. The [tool record](trace/events.jsonl) includes web queries with selected links and local command outputs. Early attempts can differ from the final version. Only check.py is needed to reproduce the final diagnostics.

2026-12-23 19:50:04 UTC — Compared the catalogue description of #339 and #1524 with three-axis monitoring and the invariant-measure literature. The efficient isotropic model purifies. With Hamiltonian feedback the radial law is unchanged. Use a two-stage coupling for mixed input, a heat-kernel minorization only on the pure boundary and a scale integral for residence times.

2026-12-23 19:51:23 UTC — The initial numerical assertion assumed the ratio of the exact residence integral to its asymptote exceeds one. At k=30 it was 0.98694. Replaced the one-sided diagnostic by a two-sided tolerance, consistent with the asymptotic statement. The rerun passed at three k values.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003407/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:52+08:00 to 2026-12-24T04:09:53+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
