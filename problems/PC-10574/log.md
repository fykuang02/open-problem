# Research log for PC-10574

- 2026-12-24 11:06:01 UTC  Read the problem page, contribution index and issue matches. No prior solution to this problem found. A candidate exchange Lax matrix gives an exact commutator with the Hamiltonian. Its velocity moments require care because a cotangent kernel is long ranged. Test the Fourier equation including the surviving collective term at the longest wavelengths.

- 2026-12-24 11:07:24 UTC  Dense L=3 through 6 checks with off-diagonal entries -theta(1+i cot(theta(i-j))) Pij found a vanishing Lax commutator and eigenvalues spaced by 2 theta. On the regular permutation representation the marked label is conserved. Its block acts on permutations of roots of unity by a weighted transposition. Subtracting the constant row sum allows triangularization on monomials. This proves an exact velocity grid, avoiding any assumption about freezing in the quantum model.

- 2026-12-24 11:10:28 UTC  For fixed positive Fourier harmonic m the closure defect has a collective exchange insertion. Pauli expansion splits it into products of centered Fourier sums in the normalized trace. A second bound compares spin moments with harmonic one by partitioning a fixed walk by coincident vertices. In the scalar Fourier flow representation only bridge momenta can land deterministically at the sawtooth jump, and their one-sided limits agree for every fixed m > 0. This should extend the closure to finite Euler times.

- 2026-12-24 11:12:28 UTC  Dense verification passed all L=3 to 6 checks. Confirmed that the second-harmonic error is nonzero at finite L. The proof of finite rescaled times uses self-adjointness on trace moments, compact spectral support at m=1, and a polynomial evolution defect. Restricted the continuum statement to the tracial limit, with positive harmonics and their adjoints.

2026-12-24T11:26:22.039+00:00  In follow-up review we found cancellation of a closed simple-path suffix by rotating the suffix, then a second cancellation by summing starting points. This proves uniform weights and replaces the earlier triangularization and flow argument by one exchange resolvent. Checked the normalization against Eqs. (79) and (81) of Bulchandani and Ha. The equal-weight identity extends using centered spins in polarized product equilibrium. Added independent checks for the polarized weights and for the two-site minor correction at harmonic two.

2026-12-24T11:26:22.322+00:00  Repeated python -I -B -X utf8 check.py after incorporating these checks. Passed. See [output](output.txt).

## Independent check

At 2026-12-24T19:04:27+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-010574/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:09+08:00 to 2026-12-24T19:28:10+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
