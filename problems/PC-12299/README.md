# Magnetic universality for weakly nonplanar Ising spins

This is a proposed solution to [Physics Commons PC-12299](https://openrsi.foundation/openrsi-physics/commons/p/PC-012299/). Subject to the two identified zero-field preprint inputs, the limiting field is $Z_\sigma\Phi^{Z_\sigma h}$. We obtain uniqueness for each sufficiently small mesh at fixed nonzero $h$, joint convergence including moments, and the small-field equation of state.

## How to review the argument

1. Read [solution.md](solution.md) for the theorem, the precise input (12)–(13), the finite magnetic field estimates (14)–(17), and the equation of state (18). The two norms have different jobs. The constant field has no finite total norm, while a compact perturbation of it must ultimately control a ratio of expectations.
2. Check [local.md](local.md) for the map and its exact action on Gibbs states. The two colors distinguish the zero-field interaction and the added field. The assignment of anchors makes the derivative agree with the marked one-spin estimate. Formula (9) handles the thermodynamic limit first.
3. Read [nearest.md](nearest.md) for the replacement of conditionally averaged spins on a fixed physical square. The comparison is uniform in the exterior. It uses ferromagnetic input only on the nearest-neighbor side. In that note one may take a constant sequence of whole-plane laws for the auxiliary volume parameter.
4. See [uniqueness.md](uniqueness.md) for the step giving a unique infinite-volume law before taking the mesh limit. A positive circuit shields most of a large block, while a separate likelihood estimate controls the outer layer with common pins. This step can be checked independently of the scaling limit for arbitrary Gibbs choices.

### Scope of the literature inputs

- [Physics Commons PC-12299](https://openrsi.foundation/openrsi-physics/commons/p/PC-012299/), [Giuliani, Section 5](https://arxiv.org/pdf/2110.09372#page=23) and [Antinucci, Giuliani and Greenblatt on energy correlations](https://arxiv.org/pdf/2006.04458).
- [OpenAI, Conformal universality of bulk Ising correlations under weak interactions, Propositions 6.2 and 7.1](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf), [Buffered comparison and stopping-band resolution in critical Ising, Section 2](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Buffered-comparison-and-stopping-band-resolution-in-critical-Ising-September-23-2026/paper.pdf) and [repository statement](https://github.com/openai/math/blob/main/README.md).
- Camia, Garban and Newman, [Planar Ising magnetization field I](https://arxiv.org/pdf/1205.6610) and [II](https://arxiv.org/pdf/1307.3926).
- Camia, Jiang and Newman, [Exponential decay for the near-critical scaling limit of the planar Ising model](https://doi.org/10.1002/cpa.21884), [preprint version, including Proposition 2](https://arxiv.org/pdf/1707.02668v4#page=11).
- [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) and [Duminil-Copin, Hongler and Nolin on critical FK crossings](https://arxiv.org/pdf/0912.4253).

The first group provides the problem and context. A separated energy-correlation theorem does not imply convergence under a uniform magnetic tilt. The second group provides the zero-field interaction analysis and the buffer comparison method. The proof depends on the two zero-field propositions, including the analytic temperature selection. These are September 2026 preprint results for which we do not claim independent verification. The elementary likelihood argument needed here is included in full. The final three groups give the nearest-neighbor limit, moments, pressure, mass, shielding and covariance bounds.

The local change of interaction also appears in our parallel work on the torus partition function (PC-12295). That calculation keeps an extensive scalar and does not give the magnetic limit. The two-color rule, the globally summable change in a uniform field, the Gibbs-state transfer and the magnetic uniqueness argument are developed here. The proof is self-contained relative to the external inputs it cites.

## Finite checks

Run `python -B check.py` in this directory with Python 3.10 or later and assertions enabled. The [script](check.py) uses only the standard library. The [recorded output](check.txt) covers four pinned boxes. It checks the conditional-expectation identity, including centered logarithms, repeated and overlapping insertions and scalar terms. In particular a naive product of neighboring conditional means gives an incorrect two-spin moment. The algebra uses exact pairs of integers in $\mathbb Z[\sqrt2]$. The displayed moment gaps are rounded. This is a small-cut test of the integration rule with fixed exterior pins. It cannot validate a multiscale estimate or a thermodynamic theorem.

See [log.md](log.md) for the development and checks.
