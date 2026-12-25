# PC-9834 research log

* 2026-12-23 17:55:15 UTC. Read the independent-block Chernoff expansion in #5201 and the distribution bounds in #4328. In an alternating two-layer chain the cells are connected. Cutting a single output only changes the log likelihood by a constant if depolarization gives a probability floor. A positive qubit map then gives two-sided forgetting. A tilt-uniform mixing estimate is needed to recover the overlap on its fluctuation scale.
* 2026-12-23 17:57:54 UTC. Separated the two fluctuations. For fixed gates a tilted prefix coupling bounds all fixed cumulants, giving the overlap to o(sqrt(m)) in its logarithm. For random gates an additive seam error allows independent long blocks, and a biased versus uniform measurement comparison gives a positive variance by orthogonal projections.
* 2026-12-23 17:59:25 UTC. Ran the full density comparison, cut and pressure-gap tests with NumPy. Considered the tail using 2m independent gate changes. The proof gives a Gaussian limit without asserting a logarithmic second-order correction.
* 2026-12-23 18:04:04 UTC. A cross-check flagged the two-gate pointwise estimate. Replaced it by a conditional overlap comparison giving the stated concentration constant for m independent cells.

[Selected tool excerpts](trace/events.jsonl) give UTC timestamps, queries, file operations and offline check output. Only public source addresses are retained for searches.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009834/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:49+08:00 to 2026-12-24T02:05:49+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
