# PC-5131 research log

* 2026-12-23 19:50:36 UTC. Studied Nelson et al. §5 and #3141. If large disjoint blocks can be represented as independently reset with very high probability on top of a one-dependent positive state, conditional mutual information crosses each block with a multiplicative loss. Test positivity after formal inversion of block depolarization via an ordered interval recurrence, using dimension-free operator activities from dual hypercontractivity. This would give a positive Gibbs construction for the full quantum state at all depths on a line.

* 2026-12-23 19:51:11 UTC. Generalized to every fixed dimension above a finite depth. Coarse block partial-trace projections define noncommuting polymer activities. Removing one block gives an operator ratio bounded by counting connected sets and deleting their neighborhoods. Invert a block depolarization, then use concavity of conditional entropy to explore a random open path from C towards A through the shield. Paths in one dimension need no smallness condition. Use local log increments to build an explicit Gibbs exponent.

* 2026-12-23 19:53:00 UTC. The finite latent-sign example has noncommuting local factors. The unheralded-reset CMI bound and the sum-of-increments Gibbs variational bound passed on this state. Exact strength estimates use a Hermitian similarity after each deletion.

[Tool excerpts](trace/events.jsonl) give UTC times, selected searches, file operations and offline checks. Only source URLs from search outputs are included there.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005131/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:50+08:00 to 2026-12-24T04:09:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
