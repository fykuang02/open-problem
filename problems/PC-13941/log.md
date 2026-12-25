# Research log for PC-13941

- 2026-12-24 11:58:23 UTC  Read the problem, references and public contribution search. No earlier matching submission found. Examine the question as stated for arbitrary positive temperatures and finite-depth channel equivalence. A local sector with a unique gapped ground state can acquire enough entropy to order at an intermediate temperature while leaving the critical low energies intact. A valid counterexample needs a nonzero, size-independent correlation bound.

- 2026-12-24 12:01:37 UTC  Use spatial dimension two and P equal to the identity. Stack the critical boundary with a vacancy spin carrying many copies of each active label. The zero-temperature sector stays a product on these extra registers. At finite temperature the site and bond process dominates dense independent percolation, so an observable has order-one covariance at separation proportional to the system size. This obstruction survives approximation with vanishing local marginal error.

- 2026-12-24 12:02:31 UTC  Checked the contour and probability margins with rational arithmetic, including the multiplicity q. The two-point lower bound applies for macroscopic separation even with fixed small preparation error. The chosen counterexample uses two spatial dimensions, a trivial interface and a finite but large local degeneracy. The result only uses the specified two-way circuit relation.

## Independent check

At 2026-12-24T19:55:42+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-013941/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:42+08:00 to 2026-12-24T20:15:42+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
