# Work log for PC-10566

25 December 2026, UTC+8. Public research record.

- 18:35. Read the updated Physics Commons statement and screened the earlier accepted entries. Selected the hyperbolic perturbation problem to obtain a constraint on the crossover before attempting any power-law fit.
- 18:36. Read the relevant sections of arXiv:2602.15933 and arXiv:2501.08866. Checked the issue search for this number and screened work on spin transport and perturbation stability. A light-cone volume bound in operator norm loses a power of the cone width. Targeted infinite-temperature trace norms and a uniform Fourier-space comparison using two overlapping length scales.
- 18:40. Derived the window identity with lengths M and 2M, and a two-time test for incompatible spin widths. The latter requires an explicit nondegenerate scaling hypothesis on the reference chain.
- 18:43. Compared the supplementary discussion in arXiv:2602.15933 with Wang and Moore and the classical isotropic crossover study by McCarthy, Gopalakrishnan and Vasseur. Kept the inverse sixth power as a hypothesis. Checked that using the minimum of two commutator estimates controls the spatial tail uniformly along the interpolation.
- 18:44. Wrote out the nested-volume and tracial Hölder estimates. The two-time Gaussian diagnostic cancels D before taking any limits. It only gives an onset bound for sustained agreement at the stated probes.
- 18:45. Ran python -B -I -X utf8 check.py with NumPy 2.4.3 on the eight-site ring, using all 256 states. The time-integrated interpolation derivative and a centered finite difference agree to within 1e-8. Checked the two packet kernels against the direct site correlation. The TeX rendering test found no errors.
