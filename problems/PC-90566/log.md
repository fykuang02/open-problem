# PC-90566 · Research record, 23 December 2026 UTC

* 2026-12-23 11:40:59 UTC. Reviewed the card, the shrinking-rate work #4822 and the pending small-weight claim #5402. Look for an entropy bound extending the allowed measurement regime.
* 2026-12-23 11:53:31 UTC. Changed approach to an annealed upper bound with exact Born conversion. Project each local two-copy measurement using the preceding Haar gate. A homogeneous vertex has persistence weight A<1 and pair-birth weight B proportional to p. At p=0 the isolated pair return generating function equals q^(-2), canceling the loss in A at first order. Interacting birth components then cost at least p^2.
* 2026-12-23 11:54:49 UTC. Use a patch of complete bonds, widening one site per side per forward layer. Choose the final cut within one site of center to put the initial wall at an active vertex. Split coincident annihilation and birth into separate ports. Every component is a path or cycle and turns cost a square root of the birth fugacity in pairs. Root open components at the O(h) exit legs and cycles at a birth vertex.
* 2026-12-23 11:56:52 UTC. Derived the isolated one-birth cycle sum H=c^2(1+H)^2 and verified the cancellation at c=q/(q^2+1). Checked the projected and direct trace formulas, leg sums vs spin sums and exit dimensions with exact finite tests. Applied Cauchy–Schwarz to the true Born records only once, after conditioning the prefix. The quadratic bulk bound still leaves fixed-rate entropy density unresolved.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090566/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:49+08:00 to 2026-12-23T20:02:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
