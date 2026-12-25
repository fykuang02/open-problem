For v3 see the [24 December work log](spin-window/log.md). The previous v2 log follows.

# H6 follow-up research log

All times are on 23 December 2026 in UTC+8. This is a summary of the research steps and verification runs. The [v1 work log](https://github.com/fykuang02/PC-4354-H6/blob/v1/log.md) covers the original argument. A full redacted session export is outside this release and would be needed for grade A inclusion.

## From edge matching to joint positivity

- 18:03–18:11. Tested what is gained by matching reduced states on overlapping stars. Started from the centers and normalized sums of their three other neighbors. Derived common operators, a one-field transfer using the second shell and the two-step recentering identity.
- 18:11–18:30. Added moments of the commuted field and tested stationarity applied to products of generators. Refined the auxiliary even band polynomial to kill the kernel at the center, axial distance two and diagonal distance two. Three scalar monomial orthogonality conditions alone had not justified that cancellation. Counting paths directly supplied a second check.
- 18:33–18:39. Replaced the edge calculation by an inequality on eight physical sites. Built the integer basis from the two independent permutations of the remaining neighbors. A regression run with the earlier compressed coefficients recovered the earlier local bounds.
- 18:39–18:43. Added the private-neighbor parity sums and their commutator rule, together with two signed moments using the dressed neighbor field. Checked both orientations against direct fermionic matrix elements. A first full certificate reduced the radial coefficient below 1.454.
- 18:43–18:48. Constructed a separate feasible point to test whether the finite list could force the second target. Searched for mixtures of local vectors and conditional moment polynomials. Used the two density matrices independently, linked by the same selected observable equations as the upper bound. The first exact example had kinetic energy above 1.362.
- 18:48–18:51. Refined the upper certificate. A smaller positive adjustment to the majorant failed certification on the positive reciprocal branch. The retained adjustment of 0.000008 times one plus frequency squared passed all four branches. The proof uses the final integer arrays directly.
- 18:51–18:56. A candidate from a discrete spectral grid failed the full interval check. Adjusted the signed spectral polynomials against Bernstein coefficient matrices and reconstructed the weights exactly. The resulting witness has kinetic energy above 1.391. Two extra parity tests detect incompatible five-site marginals. The final local reproduction run passed after extraction into a separate directory.
- 19:07–19:12. Checked the previous issue, the collection and the solution template. Prepared the English proof, retained the original submission files and replayed the five original programs and six new checks in the public layout. The numerical outputs matched the corresponding local runs.

The numerical searches used Python, NumPy and SciPy. The published finite inequalities and feasible point use integer and rational calculations in the standard library. No solver tolerance enters the proof. The optional independent operator audit uses NumPy and SciPy.
