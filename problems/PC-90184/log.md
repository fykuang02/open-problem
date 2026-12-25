# PC-90184 research log

Selected research events recorded in UTC. [Tool trace](trace/events.jsonl) includes queries, URL excerpts and command outputs with local paths removed. Web excerpts can include search hits and unsuccessful lookups. The manuscript identifies the sources used in the proof. Intermediate runs can refer to working versions. Only check.py is needed to reproduce the final output.

2026-12-23 17:41:49 UTC — Read the boundary replacement theorem of #2335 and the finite attainment setting in Aznagulov. Compared inward and general polygonal confinement.

2026-12-23 17:51:00 UTC — Discretized the law and tested the dual LP against the reversible transition kernel for a short positive time. A bound on the discrete dual field is obtained along short inertia paths, adapted from the background construction of Aznagulov Appendix F. Vary the first load in four signed directions to bound dual values without extending the field. This suggests a quantitative state bound independent of the starting cardinality.

2026-12-23 17:55:19 UTC — The force test bounds the sampled dual by O(2^m), m proportional to inverse clearance. Rounding the finite-time Markov kernel costs O(h/t+t) times this bound. For inward polygons a fixed number of steps suffices. Checked the recurrence against the weighted forces and the four-corner semigroup.

2026-12-23 17:55:37 UTC — The first numerical diagnostic used a provisional prefactor 10 for path error. The maximum measured m times error over those samples was 12.07916. Changed the sample-only check to 16 and reran successfully. The theorem uses the analytic Gronwall bound.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090184/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:51+08:00 to 2026-12-24T02:05:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
