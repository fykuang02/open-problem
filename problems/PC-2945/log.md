# PC-2945 research log

Selected research events recorded in UTC. [Tool trace](trace/events.jsonl) includes queries, URL excerpts and command outputs with local paths removed. Web excerpts can include search hits and unsuccessful lookups. The manuscript identifies the sources used in the proof. Intermediate runs can refer to working versions. Only check.py is needed to reproduce the final output.

2026-12-23 17:41:49 UTC — Inspected Titov's static test in #869. Checked what is needed beyond the first-order diffusivity bracket.

2026-12-23 17:46:38 UTC — For the total current, subtract Hamiltonian derivatives of flip-invariant local functions. The inverse flip form forces orthogonality as the Abel parameter vanishes, and the long-wave resolvent kills the same corrections at first order in wave number. Chose centered kinetic energy multiplied by the local difference of squared bonds. The overlap is exactly proportional to the expectation of its square after averaging momenta.

2026-12-23 17:46:55 UTC — In the centered kinetic family the corrector norm reduces to a weighted Dirichlet form on position functions. Its associated differential operator extends dependence by one site at each power. Testing on the residual at each finite step therefore gives a strictly improving sequence, including at fixed positive anharmonicity.

2026-12-23 17:53:27 UTC — Verified the current overlap, one-odd-site norm, bond gradient and added outer variables symbolically. The bounds in the Abel and long-wave limits are analytical.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002945/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:51+08:00 to 2026-12-24T02:05:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
