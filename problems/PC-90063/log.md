# PC-90063 research log

* 2026-12-23 17:44:20 UTC. Read the feedback problem and #1452, including its transfer formula and cold YY estimate. The growing-average replacement does not cover a single moving spin. Instead integrated entropy at short scaled times controls relative entropy density. A pressure perturbation by translates of a sparse Pauli word should then control its expectation, irrespective of its diameter.
* 2026-12-23 17:45:48 UTC. The trace cyclicity contraction extends to a perturbation with bounded support cardinality and arbitrary diameter. Individual gates pass a six-site drift and thermal-form check. Normal families continue only the scalar initial drift, which avoids requiring convergence of moving operators. Retaining the commutator with each local probe gives a necessary condition throughout the tail.

[Selected tool excerpts](trace/events.jsonl) give UTC timestamps, queries, file operations and offline check output. Only public source addresses are retained for searches.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090063/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:48+08:00 to 2026-12-24T02:05:49+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
