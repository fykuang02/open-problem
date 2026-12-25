# PC-90244 · Research record, 23 December 2026 UTC

* 2026-12-23 11:40:59 UTC. Reviewed #2549 and #4952. The bulk speed and strict width descent are already claimed. Investigate the endpoint cost d_n instead.
* 2026-12-23 11:44:01 UTC. The missing left cut budget gives a positive endpoint lower cost. Folding a complete travelling trajectory from minus to plus infinity gives bounded endpoint overhead. Inspect compactness of near-saturating profiles and determine whether a whole finite time window must follow the travelling solution.
* 2026-12-23 11:44:27 UTC. Read the calibration, tail and width arguments in the original repositories. A compactness argument propagates any nonzero limiting atom into the entire equality profile. The vanishing mean-square velocity defect gives an exact ODE for phase on every good bounded time window. The trial kinematics initially overflowed at large negative arguments. Stable sigmoid evaluation passed n=1 to 6.
* 2026-12-23 12:02:24 UTC. Rechecked the equality cases in the finite-width supplement at commit 990bdcb. Stated the control equation, arclength convention and reliance on the earlier certificate directly in this manuscript.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090244/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:49+08:00 to 2026-12-23T20:02:49+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
