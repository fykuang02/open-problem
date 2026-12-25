# PC-90011 research log

* 2026-12-23 17:46:52 UTC. Reviewed #316 and #412 on Born information and record lists. For the lower tail, choosing nonoverlapping two-layer input cones before revealing other outcomes produces a uniform purity loss. The mask itself selects the cones by a weighted path recursion. For the opposite tail, the joint two-output Shannon deficit can retain the ZZ moment by bounding the Haar third moment.
* 2026-12-23 17:48:13 UTC. Exact enumeration verified every independent-set value through eight bonds and the third-moment ratio on a rational grid. At half monitoring the stationary increments give threshold 69303/236000. For the upper tail retain the pair gain 7/6 instead of one times the Haar single-contrast second moment.

[Selected tool excerpts](trace/events.jsonl) give UTC timestamps, queries, file operations and offline check output. Only public source addresses are retained for searches.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090011/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:48+08:00 to 2026-12-24T02:05:49+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
