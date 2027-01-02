# PC-141 · YM-C1 · A full-link logarithmic Sobolev inequality for Wilson SU(2) through coupling 0.7264

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted partial result for PC-141

[Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [Block statement](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C1/)

## Statement

Use a four-dimensional periodic rectangle with every period even and at least four. With independent normalized Haar reference links, let
$$
 d\mu\propto \exp\left(\sum_p a_p\,\operatorname{ReTr}U_p/2\right)d\sigma,\qquad
 |a_p|\le0.7264 .
$$
For every smooth real function of the full link configuration we obtain
$$
 \operatorname{Ent}_\mu(f^2)\le
 2D_{\rm HS}\sum_e\mu|\nabla_e^{\rm HS}f|^2,\qquad D_{\rm HS}=4\cdot10^{10}.
$$
The metric is the unnormalized real Hilbert–Schmidt metric. Neither invariance of the observable nor equal couplings are required. In the isotropic conventions $a_p=\beta_W=4\beta$, this includes the specified $\beta\in[0,1/8]$. Applying the inequality to $1+\varepsilon g$ and comparing terms of order $\varepsilon^2$ gives Poincaré with the same constant. [Shen #15961](https://github.com/OpenRSI-Foundation/physics-commons/issues/15961) already gives a much smaller constant for variance at this cap. The new assertion here concerns entropy.

## The step that changes the argument

The [review of Chen #14808](https://github.com/OpenRSI-Foundation/physics-commons/issues/14808#issuecomment-8219423178) points out two difficulties in §6. One Cauchy–Schwarz estimate loses a sum over sites, and the stochastic kernel used in the exposure argument has an index-order problem. The following proof keeps paths separate.

1. [Pinned conditional systems](pinned.md). Near the frozen set, discard the entire branch of a neighbor with a frozen input. Account for the loss with a spatially varying error and prove two moment bounds simultaneously. Expand the derivative before applying Cauchy–Schwarz on each path. Its weight is bounded by a geometric factor times the square root of two path probabilities.
2. [Entropy and lifting](entropy-lift.md). The reverse walk, which depends on the pins, controls only the terminal score. The energy is charged to the ordinary walk on the original regular graph. This gives a fixed-order estimate and allows an improvement by counting first visits under uniform exposure. The base entropy argument uses the evolving density calculation from Chen §8.

## Dependencies and limits

* [Shen, fixed revision](https://github.com/Brandon3555-ops/pc141-ym-c1/tree/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37) supplies the fiber geometry and one-spin bounds in setup.md, the scalar and directional comparisons in loss.md, the private-neighbor and conditional variance estimates in path.md, and the marked walk estimates in turns.md and base.md.
* [Chen, fixed revision](https://github.com/Greninja933/pc-141-ym-c1-entropy/blob/553ebe61fcfafae130ece9eaa5eef243c762686f/proof.md) supplies the directed ball identities and weighting approach, the marked cluster comparison of §7 and Appendix A used by Shen, and the calculation in §8. We do not rely on Chen (17)–(20) or the claimed entropy theorem of that submission.
* [Zhang #4230](https://github.com/OpenRSI-Foundation/physics-commons/issues/4230) is an earlier source for the one-spin and marginal arguments.

These analytic inputs remain subject to review. The result is at fixed lattice spacing. It gives no continuum mass gap, and no assertion for odd periods or arbitrary external fields.

## Reproduction

Run in this directory with Python 3.10+ and the standard library.

~~~sh
python -I -B verify.py
~~~

Compare with [the full output](check_output.txt). [check_pins.py](check_pins.py) uses exact fractions, with floating-point displays for diagnostics. It takes the spin estimates and finite ordered-turn counts as inputs and recomputes the marginal budget and new inequalities. For those inputs, run the two scripts specified in the reproduction section of Shen's pinned revision. [check_paths.py](check_paths.py) tests the direction of the stochastic weights on an asymmetric example and enumerates all orders and short walks on a four-cycle. The tests illustrate the path identities. They do not verify the analytic induction. See the [research record](log.md).
