# PC-9441 research log

* 2026-12-23 18:01:10 UTC. Compared #4567's one-ray criterion with BKP Eqs. 39–42 and Definition 4.1. The insertion-specific edge rate does not constrain a component created at the first collision with nonvacuum on both wires. Projecting all the other outputs onto vacuum isolates this component exactly and it can decay via two slow modes.
* 2026-12-23 18:01:10 UTC. Derived an all-width certificate for the controlled-phase family. A fresh operator wire labels a Schur multiplier by reduced words. Distinct first-mismatch labels isolate matrix units, and the system rotation spans the traceless sector. This allows a generic perturbation argument without assuming the finite-width tests extrapolate.
* 2026-12-23 18:03:32 UTC. Checked the all-width construction against the dense-free-subgroup theorem, and read Dowling et al. on the vacuum overlap setting. The offline script matched the two-wire projection on fourteen cases and the independent word isometry in both directions at widths one and two. The unperturbed point only supplies strict inequalities. A Baire argument gives the fixed all-width gate.

* 2026-12-23 18:05:35 UTC. Cross-review of the width certificate found no issues. Added a corollary for arbitrary prescribed order by taking a sufficiently small positive rotation angle.

[Selected tool excerpts](trace/events.jsonl) give UTC timestamps, queries, file operations and offline check output. Only public source addresses are retained for searches.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009441/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:49+08:00 to 2026-12-24T02:05:49+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
