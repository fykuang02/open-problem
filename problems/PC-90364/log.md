# PC-90364 research log

Selected research events recorded in UTC. [Tool trace](trace/events.jsonl) includes queries, URL excerpts and command outputs with local paths removed. Web excerpts can include search hits and unsuccessful lookups. The manuscript identifies the sources used in the proof. Intermediate runs can refer to working versions. Only check.py is needed to reproduce the final output.

2026-12-23 17:41:49 UTC — Reviewed the moving-energy estimate of #3627. Examined the number of transverse directions required by the late cut test.

2026-12-23 17:44:43 UTC — The transverse cut event gives a width-linear lower bound using a three-coordinate degree argument. A relative derivative estimate on the pushed Haar density controls two distinct cuts without any volume-dependent constant. Combining this with factorial finite-speed tails suggests a Poisson law and finer silent intervals during growing logarithmic horizons.

2026-12-23 17:46:04 UTC — For t up to b log N, the two-site bound and the intensity lower bound require N log(N) exp(6t) h^2 to vanish on the inverse flux scale. This yields b<1/18. Discarding gaps between blocks handles the global constraint on initial gaps. Checked Haar flux and constrained determinants.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090364/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:52+08:00 to 2026-12-24T02:05:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
