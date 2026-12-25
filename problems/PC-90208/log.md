# PC-90208 research record

* 2026-12-23 17:14:54 UTC. The previously submitted commuting cutoff and general rate suggest testing finite termination for mobile excitations. The squared Hamiltonian separates into one-particle and two-particle terms for a free band, with an explicit local positivity certificate still to check.
* 2026-12-23 17:17:59 UTC. The three-site certificate reduces to two single-particle end diagonals summing to the hopping times the band center. Schur complementation in the two-particle block gives an exact criterion, including its dependence on the bond representative. At a common gap 3/2 the symmetric split (1,1) fails whereas (3/2,1/2) succeeds for hopping 1/4 and double occupancy energy 1/2.
* 2026-12-23 17:18:52 UTC. Verified the original unsymmetrized g_3 with the divergence shifted by f(h)/2 using rational arithmetic. The 616 cases agree with direct principal minors. Ground-state uniqueness includes states defined by local stability via interval reset. No finite-cutoff claim beyond the three-site test.

[Selected tool events](trace/events.jsonl) give UTC timestamps, public searches or lookups, edits and offline check output. Entries are excerpts with local directory names removed. Research notes are separate from tool events.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090208/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:22+08:00 to 2026-12-24T01:35:23+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
