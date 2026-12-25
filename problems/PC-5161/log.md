- 2026-12-24T05:56:56.9222706+08:00 Compared the card and #2973, including the active-support theorem in its pinned proof, with arXiv:1509.03968 and 1D operator-growth literature. A first idea with exactly frozen sectors would require assumptions on sector weights. Instead use charges on intervening sites to make strongly driven cells commute across shared spins. Noncommutation within every cell can be order one. Count the extensions of a nested commutator interval, which must each use a weak long bond. Target an exponent of order (Omega/Lambda) log[Omega/(epsilon Lambda)].

- 2026-12-24T05:57:56.0307662+08:00 Located the one-dimensional Bell-polynomial counting argument in arXiv:1911.09672. Adapted it to weighted interval extensions and directly truncated the Heisenberg series at the common total degree, keeping the unitary remainder. To exclude a no-heating construction, built a constrained domain-wall path with endpoint rank-one drive and exact one-photon resonance. python -I -B -X utf8 check.py verified every extension count at depths through 14 in an auxiliary interval model. For wall length 12 and hopping 1/10, the exact Krylov determinant is 10^(-78).

- 2026-12-24T06:08:27.6066151+08:00 Rechecked formal cancellation through degree p−1 and that truncating the ordered Heisenberg integrals leaves an outer unitary conjugation. The example uses a drive amplitude tuned very small at large block length. It establishes absorption, with no assertion of a matching heating-rate lower bound.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005161/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:56+08:00 to 2026-12-24T06:10:56+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
