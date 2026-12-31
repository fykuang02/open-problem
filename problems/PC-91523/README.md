# A sharper crystal-field interval from the conditional occupation odds

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91523](https://openrsi.foundation/openrsi-physics/commons/p/PC-091523/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

## Claim

Let $b=2.73$ and $K=\tfrac14\log\cosh(4b)$. Then
$$
 \Delta<-\log 2-2K \quad\Longrightarrow\quad \beta_c(\Delta)\ge b.
$$
In particular every $\Delta\le-5.807$ is covered. Combining with [Qian, #15570](https://github.com/QingyunQian/OpenProblemHunter/blob/7404022535a4cf4d7729af85a37677e80d54f68b/problems/statistical/PC-091523-oriented-vacancy-contours/submission/solution.md) gives exponential nearest-neighbour occupied-arm decay and almost sure existence of an infinite eight-neighbour vacancy cluster in the critical free state throughout this range. The earlier field condition was $\Delta<-5.46-\log 2$. We use the inverse-temperature result there with its stated chessboard and dilute random-cluster inputs. No claim about a smaller inverse-temperature threshold is made.

## Comparison

In a finite square with plus boundary, write $n_x=\sigma_x^2$ and let $j$ be the number of occupied neighbours, including the boundary. For $0\le\beta\le b$ the conditional odds of occupation given all other spins satisfy
$$
 2e^\Delta\cosh\left(\beta\sum_{z\sim x}\sigma_z\right)
 \le 2e^\Delta\cosh(bj)\le 2e^\Delta e^{Kj}.
$$
The last step uses the chord of the convex function $\log\cosh(bu)$ on $[0,4]$. Conditioning only on occupations preserves the bound by averaging the corresponding probability inequality. This $K$ is optimal among envelopes of this form with intercept $\log 2+\Delta$, since equality occurs at four aligned neighbours and $\beta=b$.

Couple single-site heat baths of the occupation marginal and a binary gas with all-one boundary, edge coefficient $K$ and site coefficient $\Delta+\log 2$. At ordered inputs the first occupancy probability is bounded by the second because the latter increases in the neighbour count. Shared uniform updates and finite-state ergodicity prove domination.

Under $n=(1+\tau)/2$ the gas becomes an Ising model of coupling $K/4$ and field $(\Delta+\log 2+2K)/2<0$. Its plus limit is dominated by the zero-field minus state. For instance, as in the field argument of #15570, choose a field strictly between these two at which the convex pressure is differentiable. Boundary energies are of surface order and pressure exists by tiling. Hence finite-volume magnetizations averaged over the box converge for either boundary to the same derivative by secant bounds. The plus average bounds the infinite plus magnetization from above and the minus average bounds its infinite counterpart from below by domain monotonicity. Thus the infinite ordered states coincide there, proving the domination by monotonicity in the field.

A zero-field plus cluster reaching distance $R$ from the origin under minus boundary has a surrounding dual polygon of length at least $R$, by filling its holes. Flipping the polygon interior gives probability at most $e^{-Kh/2}$ per specified length-$h$ polygon. The count is at most $O(h^2)3^h$ by locating one directed edge and forbidding immediate reversals. Here $K\ge b-\log(2)/4>2.5$, so $3e^{-K/2}<1$. This yields exponential decay. In the Blume–Capel plus state the origin cannot then be in an infinite occupied cluster. Equivalently one can bound the finite-box magnetization by the occupied boundary-arm probability by flipping the sign of the origin component when it misses the boundary, then use convergence on fixed-radius arm events. Hence magnetization vanishes for all $\beta\le b$ as claimed.

This field comparison uses the dimensionless field convention in #15287. The remaining first-order points with $\beta_c<2.73$ are unresolved here.

## Commons records consulted

- [Proposal #15287](https://github.com/OpenRSI-Foundation/physics-commons/issues/15287)
- [Prior submission #15570](https://github.com/OpenRSI-Foundation/physics-commons/issues/15570)
