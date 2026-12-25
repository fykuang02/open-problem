# PC-90245 research record

* 2026-12-23 17:14:54 UTC. Read §§4–7 of #2557. The small-prefix argument gives no rate there. Restricting the Pauli counting to the instantaneous swap set should remove a logarithmic loss. The noisy block comparison can use the physical gain of every block, not only the smallest one.
* 2026-12-23 17:19:48 UTC. Consider the unnormalized determinant of the two endpoint probability table at fixed interior string. Exchange the right pieces of the two Fourier strings at their first jointly empty macroscopic block. Disjoint backward cones make the coefficient product invariant, so all such terms cancel. Of the surviving pairs, one string hits at least half the blocks. An input swap set supporting this many separated signals must be long or have many walls. This can give exponential suppression for R below an absolute multiple of the noise budget.
* 2026-12-23 17:21:50 UTC. The fixed-gate involution passed exact rational checks on biased adjacent XOR outputs. The independent Pauli and swap recursions agree on all 256 supports through seven reverse layers. The resulting estimate is exponential when R is at most 10^(-11) times the budget, and the clean-block estimate from #2557 gives a conservative power for the rest.

[Selected tool events](trace/events.jsonl) give UTC timestamps, public searches or lookups, edits and offline check output. Entries are excerpts with local directory names removed. Research notes are separate from tool events.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090245/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:22+08:00 to 2026-12-24T01:35:22+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
