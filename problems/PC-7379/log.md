# PC-7379 research log

Selected research events in UTC. The accompanying machine-readable trace records calls and results, with web responses reduced to extracted URL samples. These samples can include search hits that were not relied on or links that failed to open. Sources used for the argument are linked in the manuscript.

2026-12-23 17:14:52 UTC  Compared the wired-window question with the density theorem and stationary sampling. Investigate a quantitative conditional restriction on possible local limits.

2026-12-23 17:30:22 UTC  Compared one-site weak stabilization with exact sampling and Green balance. The trace process without sleep in a window admits lower and upper bounds for the all-vacant cylinder with exterior events. Read Johnson, Junge and Meisel on one-dimensional regularity and developed a disjoint-block lower-tail bound for arbitrary local patterns.

2026-12-23 17:32:53 UTC  Solved the exact absorption equations for all subsets of three sites at two rates and verified both bounds on all exterior events. Checked Stauffer and Taggi's weak stabilization and one-site Green estimates, and distinguished the exterior-event and frequency conclusions.

2026-12-23 17:33:50 UTC  Matched the card URL with the local catalog snapshot, rechecked the submission search and reproduced output.txt from a separate Python process.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007379/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:26+08:00 to 2026-12-24T01:35:26+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
