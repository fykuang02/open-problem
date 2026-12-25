# PC-1126 research log

* 2026-12-23 11:38–11:40 UTC · Inspected the catalogue, contributions and initial papers. No accepted result for this identifier appeared in the catalogue.
* 2026-12-23 11:47:25 UTC · Read Damanik, Han-Lemm-Schlag and the recent large coupling abstract. Derived a second-order transfer expansion with control by dyadic sums. The same-sign terms require uniform bounds for quadratic sums with arbitrary linear phase.
* 2026-12-23 11:49:06 UTC · Completed all-order transfer bounds and the matching finite-scale lower estimate for bounded type. Independent checks reproduced the ordered expansion and phase moments. No infinite-scale lower bound follows.
* 2026-12-23 12:01:56 UTC · The dyadic product bounds also control the lifted Dirichlet phase along the coupling segment, giving a coarse integrated density of states estimate. Uniform subinterval control transfers to resolvents at imaginary part 1/T and a prelocalization transport estimate. Reviewed Damanik and Tcheremchantsev for the transfer-to-dynamics principle.
* 2026-12-23 12:03:55 UTC · Verified the Dirichlet phase lift and transfer factorization at complex energy in the check script. The integrated density of states and ballistic transport conclusions remain restricted to interior coarse resolution and finite coupling-dependent times.
* 2026-12-23 12:05:50 UTC · Reviewed scope and reproduced check.py. Selected command results and web heading excerpts, with times from the tool session, are recorded in trace/events.jsonl. The research chronology may overlap this extract.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001126/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:07:53+08:00 to 2026-12-23T20:07:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
