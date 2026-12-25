# PC-90679 research log

* 2026-12-23 12:25:28 UTC · Reviewed the question, the list of recorded solutions and source-paper metadata. No prior solution is listed for this problem in the catalogue.
* 2026-12-23 12:38:23 UTC · Developed a route to milestone 1 via a finite-depth strong-coupling transformation and bond variables in each global particle-hole sector. The sector seams require a product-vacuum stability statement without translation invariance. I will use a direct trace-class slab expansion, including a bound on high local excitations by probing a local source.
* 2026-12-23 12:38:53 UTC · The fixed bond Ising cost is at least t squared over U by the coherent-phonon integral. Pair transfer is exponentially small relative to this cost at fixed large U over omega. To compare the spin and charge sectors with different fermion seam signs, distribute the twist uniformly and use a real ground vector. This costs order t/L.
* 2026-12-23 12:43:07 UTC · Second proof review. Derived explicit conservative constants by anchoring one rotated perturbation on each original bond. Seams can be moved by a diagonal interval parity on the dual lattice, so all time polymers occupying fewer than L space-time vertices have equal activities in the two sectors. Will add the resulting doublet estimate.
* 2026-12-23 12:44:36 UTC · Added constants throughout, an explicit finite-parameter open region, the charge and spin seam comparison, and the doublet splitting estimate. Reviewed the unbounded domain by graph-norm invariance before passing to finite dual cutoffs, and used real parts of the log traces in the spectral comparison.
* 2026-12-23 12:46:23 UTC · The independent small calculations reproduce both seam choices for a two-hop bond, the numerical bounds of the slab expansion and a two-label cyclic time trace. The current choice of parameters is intentionally conservative and leaves the high-frequency question undecided.
* 2026-12-23 12:48:06 UTC · Rechecked the local prior-issue list and proof scope. Repeated the script and matched output.txt. Selected actual commands, results and web heading excerpts are recorded in trace/events.jsonl with tool-session times.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090679/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:00+08:00 to 2026-12-23T20:48:01+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
