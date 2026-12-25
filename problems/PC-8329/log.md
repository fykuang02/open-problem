# PC-8329 research log

* 2026-12-23 19:57:46 UTC. In #4324 the sequential triple folds have seams where the old coordinates come together, giving only a subsequence for one among four arrangements. Use overlapping forward sweeps of three consecutive blocks and backward sweeps of two. Every site has exactly five visits. The earliest and latest occurrences are separated uniformly across seams. This should yield two-sided order for every late time with no growth-rate assumption on the position error.

* 2026-12-23 19:58:15 UTC. For block j of length m, the times of first and last visits are 5u−2m−4s+o(m) and 5u+6m−4s+o(m), s the within-block offset. Inverting the sawtooth shows that the width has exact Cesàro asymptotics if the seed position error is o(m). Integrate the inverse difference by Fubini instead of approximating individual crossings.

* 2026-12-23 19:59:30 UTC. The initial count missed four and two visits at the first two blocks. Two short out-and-back traversals correct those counts. Finite enumeration now passes with 16,111 and 355,305 columns. Specified the outer contour convention for Hermitian probes to allow for local cancellation near the last register transition.

[Tool excerpts](trace/events.jsonl) give UTC times, selected searches, file operations and offline checks. Only source URLs from search outputs are included there.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008329/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:50+08:00 to 2026-12-24T04:09:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
