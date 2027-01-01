# PC-4354 H3 · Pair order as a function of density and the mass near zero momentum

Feng-Yuan Kuang · Huazhong University of Science and Technology

**Partial result for PC-4354, H3.** The [fixed-radius extension](../h3joint/README.md) is part of this study. The [research log](log.md) records the work of 30 December 2026 and [reproduction on 1 January 2027](REPLAY.txt). The model, normalization and zero-momentum question are those of [H3](https://openrsi.foundation/openrsi-physics/hubbard-2d/H3/). The bound of 0.20 remains open. See [the proof](PROOF.md), [the scalar checker](verify.py), [the joint checker](trade.py) and [source notes](SOURCES.md).

## Results

On square tori with $t=1$, $t'=0$, $U=8$, take fixed total numbers with $N/L^2\to n$. Write $V=L^2$, $D_q=V^{-1}\sum_x e^{-iqx}\Delta_x$ for the normalized singlet in the proof, and $A=2\sqrt{\limsup\langle D_0^\dagger D_0\rangle}$. The rows apply to **every sequence of states whose energy density tends to the thermodynamic minimum at its limiting density**. In particular they apply to the supremum over the entire ground space at fixed total number. A constrained spin sector whose energy density stays above that minimum is outside this statement.

| Density interval, inclusive | Strict upper bound on $A$ |
|---|---:|
| $[0.86,0.92]$ | 0.2300 |
| $[0.8733,0.92]$ | 0.2200 |
| $[0.875,0.92]$ | 0.218818897 |
| $[0.88,0.92]$ | 0.21553 |
| $[0.89,0.92]$ | 0.21237 |
| $[0.90,0.92]$ | 0.21038 |
| $[0.91,0.92]$ | 0.20938 |

The same table holds for the largest individual peak at a momentum tending to zero, and for bounded spatial weights of modulus at most one whose mean nearest-neighbor variation tends to zero. See [§3.1](PROOF.md).

At $n=7/8$ the bound 0.218818897 already follows from the plane-wave certificates of [Jiewen Wang, #7079](https://github.com/OpenRSI-Foundation/physics-commons/issues/7079), the energy improvement in [#13792](https://github.com/OpenRSI-Foundation/physics-commons/issues/13792) and scalar optimization. Wang reported 0.21933 with the previous energy. To obtain the density intervals we keep the density coefficient of each certificate and restore the high-field constraint from [Wang, #5902](https://github.com/OpenRSI-Foundation/physics-commons/issues/5902).

## A collective bound and a consequence for phase separation

At $n=7/8$ write $R_q=V^{-1}\sum_x e^{-iqx}(n_x-7/8)$ and use the distance to zero on the momentum torus. Define
$$
 M=\lim_{\epsilon\downarrow0}\limsup_L\sum_{|q|<\epsilon}\langle D_q^\dagger D_q\rangle,\qquad
 W=\lim_{\epsilon\downarrow0}\limsup_L\sum_{|q|<\epsilon}\langle R_q^\dagger R_q\rangle .
$$
The sums include $q=0$. The charge term there vanishes in the limit. We obtain
$$
 2\sqrt M<0.22371,\qquad
 4M<(0.218818897)^2+0.515 W .
$$
This controls an entire shrinking neighborhood, even if the number of modes diverges. If $2\sqrt M\ge0.22$, then $W>0.00100638$, and the infinite-lattice ground energy $e(n)$ must be affine on an interval straddling $7/8$ of length greater than $0.06344$. In particular, if no such coexistence interval exists, the collective amplitude is below 0.22. If there is no affine interval with $7/8$ in its interior, then $W=0$ and the sharper single-mode bound applies to the entire neighborhood.

These implications do not assert that phase separation or pair order occurs. A converse would require information about the actual states.

## Individual modes off the origin

The [small-momentum proof](../h3joint/README.md) additionally bounds the strongest individual peak at density $7/8$. If $Q=\limsup |q_L|\le0.04$, the amplitude is strictly below $0.218818897+0.406 Q$. For $Q\le0.025$ the direct bound is 0.228294.

## Verification scope

For comparison, [our earlier H3 submission #6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760) gives $A<0.230496$ by a different certificate with integer and rational arithmetic. That result keeps its own verification status. Here the small numerical improvement at $7/8$ uses updated inputs. The main extensions concern an interval of densities, collective mass and nonzero momenta. The $0.218818897$ bound carries the error assumptions of both upstream computations. We make no claim of an end-to-end exact certificate or a Lean verification for this bound.

See the [replay record](SOURCES.md#replay-record) for the matrix and energy checks.

The new scalar comparisons use integers and rational numbers. The plane-wave positivity input and the improved trial energy use binary64 calculations with analytic error bounds. The conclusion inherits those hypotheses. The two scalar programs alone do not verify the source matrices, contractions or analytic arguments. The numerical constants refer to normalized amplitudes, not squared amplitudes.
