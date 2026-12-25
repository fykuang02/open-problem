# PC-10401 research log

Selected work entries with UTC timestamps. The [tool record](trace/events.jsonl) includes web queries with selected links and local command outputs. Early attempts can differ from the final version. Only check.py is needed to reproduce the final diagnostics.

2026-12-23 19:52:10 UTC — Read #4356 and #5602, including the posterior rate condition for disconnected silent classes. In a marked spatial jump process with partial bijections for each public event, all alternatives follow a finite killed pair chain. Extract the rate from surviving classes, then distinguish bounded loss from square-root loss by the compensated jump covariance at a tie.

2026-12-23 19:53:25 UTC — On rings of sizes 3, 7 and 19, the independent generator and Poisson solves gave the predicted loss rate in each regime. At equality the square-root coefficient is about 0.754775 for p=2/log(2), m=1/log(2), a=3, b=1.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010401/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:52+08:00 to 2026-12-24T04:09:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
