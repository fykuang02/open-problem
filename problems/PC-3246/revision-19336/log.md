# PC-3246 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:06+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003246/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:37+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the observables in inhomogeneous and fluctuation theories, including the dependence of the preparation on the field. I computed the endpoint projection before the small-wavevector expansion, controlled the remaining spectral moment by the pair Hessian and tested the signs with an independently differentiated Fourier propagator.

No matching GitHub issue was found. I use path information as in Dechant and Sasa to address the relation studied in the inhomogeneous GMCT and beta-relaxation papers of Laudicina and collaborators. Endpoint subtraction, pair-force cancellation and a residual covariance matrix inequality yield a test independent of a closure.

## Verification

- 2027-01-02T07:37:53+08:00 · Study file modification time.
- 2027-01-02T07:41:47+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Original output](https://github.com/fykuang02/open-problem/blob/0ff3be8c7a475f44e888a2ed7aa151b56c009a66/problems/PC-3246/check_output.txt).
- NumPy quadrature checks the pair Hessian identity on the two-particle torus. Direct perturbation of the free Fourier semigroup checks the response and the two residual inequalities.

**Scope.** The curvature test requires nonzero limiting covariance with the density, specified regularity and nonzero modes approaching zero after the volume limit. Neither hard-core dynamics nor matching in actual three-dimensional supercooled liquids is established.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003246/) · [Laudicina et al., inhomogeneous theory](https://arxiv.org/abs/2208.07578) · [Laudicina, Janssen and Szamel](https://arxiv.org/abs/2512.13092) · [Janssen](https://arxiv.org/abs/1806.01369) · [Dechant and Sasa](https://arxiv.org/abs/1804.08250)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Revision of #19336

- Reviewed the [request for changes](https://github.com/OpenRSI-Foundation/physics-commons/issues/19336#issuecomment-8297823772) and [Xiao Huang’s single-mode analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/19598). Separated the finite-volume inequality from the thermodynamic curvature test. The variance includes the direct pair term, rendering scalar normalization insufficient in the extensive cumulant regime. Added explicit assumptions for the three-point terms.
- Derived the free-gas expressions for the single product and a spatially localized alternative. I kept the exchanged two-label term at $k=-l$ when summing over internal modes. Direct enumeration of the initial phases provides an independent finite-particle check.
- 2027-01-02T18:43:33+08:00 · Ran `python -I -B -X utf8 check.py` with NumPy. The original checks still pass. At $k=q=2$, $D=1$, $t=0.3$ the single-mode fraction multiplied by $N$ is 0.250886 at $N=2,10,50$. Four-mode sums passed label enumeration at $N=1,2,4$. For a separate smooth window with $q=0.5$ the continuum fraction is 0.13143779. The largest discrepancy in the three moments decreased from about 0.000468 to 0.0000293 as the one-dimensional box length increased by a factor of 16 at fixed density.
- These are ideal-gas controls. The actual liquid and the critical length exponents remain open. This log is a summary.
