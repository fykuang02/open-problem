# Geometry and the finite-size term of a weakly perturbed Ising model

[Physics Commons PC-12293](https://openrsi.foundation/openrsi-physics/commons/p/PC-012293/)

**The general assertion for smooth domains fails under ordinary site digitization.** The rectangular torus and the straight free-ended cylinder do have universal shape functions on the massless branch, using a stated research-preprint input. The distinction matters even at Euler characteristic zero.

## 1. Smooth boundaries

Take $D_n=n\Omega\cap\mathbb Z^2$ with the same origin and free-boundary rule throughout. There is a single bounded $C^\infty$ Jordan domain, with $\chi=1$, for which for every fixed surface coefficient $S$ and every $0<\alpha<1$,
$$
 \limsup_{n\to\infty}
 \frac{\big|\log Z(D_n)-p_\infty |D_n|-Sn\big|}{n^\alpha}
 =\infty.
$$
This includes arbitrarily weak positive Ising pair couplings across both plaquette diagonals, at their actual critical point. It also holds in the pure model. It persists with any fixed weights on any fixed finite window of lattice occupancy patterns. In particular, replacing continuum perimeter by a count of boundary bonds does not fix the problem. One can include a fixed smooth hole to obtain the same obstruction at $\chi=0$.

The [construction and proof](smooth.md) use four choices of small additions to a flat part of a boundary. Their mixed difference cancels every bounded-range geometric count. Correlations through the sample give a strict positive mixed difference of log partition functions. Extremely low smooth bumps encode the choices at successive scales while preserving all previous samples. A simultaneous choice for a finite net of parameters at each stage makes the finished domain independent of the proposed coefficients and of the couplings in the stated class.

[The surface argument](surface.md) shows that the order-$n$ coefficient really exists for ferromagnetic pairs at a continuous transition, in particular the critical nearest-neighbor model. This is compatible with a sublinear error larger than every fixed sublinear power on subsequences. The counterexample itself uses **no** hypothesis about the nature of the transition and no new preprint input.

There is consequently no logarithmic coefficient on the full stated class after subtraction of the leading surface contribution. This does not determine what happens on a disk or for analytic boundaries. An additional prescription for subtracting nonlocal subleading contributions or averaging over lattice placements would need a separate analysis.

## 2. Two flat geometries

For these results the perturbation may be signed and involve general even spin products of bounded range with square symmetry. Use $N$ for the circumference or horizontal period, $M$ for the number of rows and $u=M/N$. Let $\theta_j$ be the Jacobi theta constants and $\eta(q)=q^{1/12}\prod_{l\ge1}(1-q^{2l})$.

* On the [torus](torus.md), after subtracting $NMp_\lambda$, the limit at fixed aspect ratio is
$$
 \log\frac{\theta_2+\theta_3+\theta_4}
            {(4\theta_2\theta_3\theta_4)^{1/3}},\qquad q=e^{-\pi u}.
$$
* On the [straight cylinder](cylinder.md), subtract $NMp_\lambda+2Ns_\lambda$ for two free ends. The periodic-spin limit and the additional antiperiodic result are
$$
 z_+(u)=\tfrac12\log(\theta_3/\eta),\qquad
 z_-(u)=\tfrac12\log(\theta_2/\eta),\qquad q=e^{-2\pi u}.
$$

Both results hold as long as the respective aspect ratio tends to a finite positive value, without parity constraints. [The cylinder product calculation](reference.md) agrees with Greenblatt (44) in the periodic sector. For antiperiodic spins we obtain an extra $\tfrac12\log 2$ from the zero momentum in the product. With the continuous surface amplitude, the residual factor there is $\sqrt2$. This difference in the additional twisted result does not affect the periodic answer requested in the problem.

**Dependency and overlap.** The weak-interaction analysis uses the decaying plane trajectory and the flat boundary estimate in the September 2026 OpenAI preprint below. The critical branch is identified by its massless correlations there. We have not verified the full upstream radial estimates independently. The torus appendix and its [map](local.md), [signs](signs.md) and [free products](free.md) reproduce our companion calculation for [PC-12295](https://openrsi.foundation/openrsi-physics/commons/p/PC-012295/) for completeness. The smooth counterexample, existence of its leading surface term, free-end comparison and cylinder calculation are separate work for this question.

## 3. Checks

With Python 3.10 or later and assertions enabled, run these two commands in the materials directory. Both use only the standard library.

```sh
python -B smooth_check.py
python -B cylinder_check.py
```

- [Boundary script](smooth_check.py) and [results](smooth_check.txt) test the mixed differences by integer transfer and count all patterns through the chosen radii. The exponents in the displayed tiny positive ratios are not used to infer their signs. Those signs are determined by exact integer comparisons.
- [Cylinder script](cylinder_check.py) and [results](cylinder_check.txt) check integer polynomial identities and both seam signs by finite spin sums. The shape and finite-size diagnostics use floating point.

These checks test finite identities, not the asymptotic existence proof or the preprint assumptions. See the [work log](log.md).

## 4. Sources

- [Physics Commons PC-12293](https://openrsi.foundation/openrsi-physics/commons/p/PC-012293/) and [Giuliani, equations (5.1)–(5.5)](https://arxiv.org/pdf/2110.09372#page=24).
- [Giuliani and Mastropietro on the central charge](https://arxiv.org/pdf/1211.3030), [Hucht on rectangles](https://arxiv.org/pdf/1701.08722) and [Antinucci, Giuliani and Greenblatt on cylinder energy correlations](https://arxiv.org/pdf/2006.04458).
- Greenblatt, [SciPost Phys. Core 8, 017 (2025), (44)](https://art.torvergata.it/bitstream/2108/409524/1/Cylinder%20disorder%20observable%202025.pdf#page=8) and [arXiv:2407.03100v3](https://arxiv.org/pdf/2407.03100v3#page=8).
- [OpenAI, Conformal universality of bulk Ising correlations under weak interactions, Theorem 1.1, Propositions 4.6 and 6.2](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf) and [repository statement](https://github.com/openai/math/blob/main/README.md).
- [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9), [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) and [Duminil-Copin, Hongler and Nolin on critical FK crossings](https://arxiv.org/pdf/0912.4253).
- [Svane on local digital estimators](https://arxiv.org/pdf/1310.1783) for context.

The published long-cylinder and energy results address related observables. Svane studies geometric estimation from digitizations. Here the pattern densities of the constructed curves converge to first order. The obstruction uses the interaction between additions that no single pattern window can see together.
