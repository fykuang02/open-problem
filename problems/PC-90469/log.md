# PC-90469 research log

* 2026-12-23 17:52:34 UTC. Reviewed #4323 and #5435 and used their lower bounds to list the surviving ten-pulse count vectors. A single spectator coupling should impose perfect gauge transport in both directions. For an untouched spectator, examine the 56-singlet branch between the two pulses on 45, where the four Pauli components must match separately. The zero compressed spin case requires also testing the target triplet branch.
* 2026-12-23 17:54:39 UTC. Count enumeration leaves four vectors. A first finite spin check used a triplet on 45 in the test meant for 56. Reversing the three spin factors corrected the check. Both triplet-output and singlet-output components of the 45 Pauli coupling on a 56-triplet code input are nonzero. When the compressed site polarization vanishes the triplet-output equation forces no relative phase between the two 56 sectors in the middle.

[Selected tool excerpts](trace/events.jsonl) give UTC timestamps, queries, file operations and offline check output. Only public source addresses are retained for searches.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090469/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:49+08:00 to 2026-12-24T02:05:49+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
