# Rectangular tori, determinant constraints and selection of plaquettes

This note uses Jinchen He's [PC-141 submission #15438](https://github.com/OpenRSI-Foundation/physics-commons/issues/15438) at [revision 1f91048][he]. His [pressure argument][pressure] (P1) gives a prescribed-set bound for unitary cubes. His [rank comparison][ranks] (R5) identifies their moving-coupling interval, and [the subgroup comparison][order] §4 already transfers moving means between unitary and special unitary cubes.

## Setting and claims

Take the same closed group $\mathrm{SU}(N)\subseteq H_N\subseteq\mathrm U(N)$ on every link, probability Haar reference measure and exponent $N^2\beta\sum_p x_p$, once per geometric face, where
$$
 z_p=x_p+i y_p=\operatorname{Tr}U_p/N.
$$
Use four periodic side lengths $L_i\ge3$, volume $V=\prod_i L_i$ and $R=\min_i L_i$. Define $a,b$ as the joint liminf and limsup of the single-face real mean on **unitary hypercubes** as rank and side diverge and $\beta\to10$. Write $I=[a,b]$. All constants below are uniform in the group and aspect ratios.

* Choose a group $H_N$ and a rectangle at **every** sufficiently large rank $N$, with $R(N)\to\infty$. Each face orientation has precisely $I$ as its set of subsequential means allowing $\beta\to10$. All six means agree to $O(\sqrt{R^{-1}+N^{-1}})$ near ten.
* For each $\epsilon>0$, sufficiently large $N,R$ and $\beta$ sufficiently near ten, every prescribed nonempty set $S$ of distinct faces satisfies
$$
 \Pr\left\{\frac1{|S|}\sum_{p\in S}\operatorname{dist}(z_p,I)\ge\epsilon\right\}
 \le e^{-c_\epsilon N^2|S|}.                                      \tag{C1}
$$
Distance is in the complex plane. The same estimate holds for finite sets in any translation-invariant infinite-volume Gibbs law at these ranks and couplings. Section 4 gives a matching exponential order for small fixed tolerances and the cost of selecting faces after observation.

## 1. A homogeneous orientation estimate

Index the six coordinate planes by $i$, put $X_i=\sum_{p\parallel i}x_p$, $X=\sum_iX_i$ and $D_i=X_i-X/6$. We claim
$$
 \frac1{N^2V}\log\mathbb E e^{N^2 sD_i}
 \le C(s^2+R^{-1}+N^{-1}),\qquad |s|\le1.                              \tag{C2}
$$
Take $\beta$ in a small fixed neighborhood of ten. First consider the unitary cube of side $M$. The estimate immediately preceding (P4) of [the pressure argument][pressure] bounds the left side by $C(s^2+1/M)$. This uses the orientation comparison (P3).

For a rectangular torus with group $H_N$, couple each Haar link to a Haar special unitary link by removing its scalar factor $e^{i\phi/N}$, where $\phi$ is the principal argument of its determinant. Conditional on this determinant, the residual link is Haar special unitary by invariance, since $H_N$ contains the entire determinant fiber. The same holds for a unitary link. Each normalized plaquette trace changes by at most $4\pi/N$ under the removal. Therefore either partition function, tilted or untilted, changes by $O(1/N)$ in normalized logarithm on replacing $H_N$ by the unitary group. This comparison is uniform for bounded coefficients.

Choose $M$ an arbitrarily large multiple of all four side lengths. Tile the cube with the given rectangle and rewire each boundary to make a disjoint union of periodic rectangles. The link integration variables, labeled by origin and axis, are unchanged. Only $O(M^4/R)$ faces can change, each with cost $O(N^2)$ in the exponent. The normalized log of the partition function thus changes by $O(1/R)$. Both actions here are homogeneous by orientation, so each small partition function is identical. Comparing the two partition functions separately proves (C2). Jensen at $s=\pm\sqrt{R^{-1}+N^{-1}}$ gives the orientation estimate.

## 2. Slopes and limit orders

Set $f_{N,L}=\log Z/(6N^2V)$, with $L$ the side vector, so $f'_{N,L}=\mathbb E X/(6V)$. Relative to the infinite-volume unitary pressure $f_N$ of [He][ranks],
$$
 |f_{N,L}(\beta)-f_N(\beta)|\le C(R^{-1}+N^{-1}).
$$
This follows from the same two comparisons with the untilted coupling, sending $M$ to infinity.

Along any locally uniform pressure subsequence $f_N\to f$, all limiting derivatives at moving couplings lie in $\partial f(10)$ by convexity. Conversely for $v\in\partial f(10)$ minimize
$$
 f_{N,L}(t)-vt+(t-10)^2
$$
on a compact neighborhood of ten. The minimizers tend to ten by uniqueness for the limiting objective, so eventually are interior and give derivatives tending to $v$. Compactness follows from the uniform Lipschitz bound and normalization at zero. By (C2) all orientations have these same limits. The union of these slope intervals is $I$ by (R5). Complex means are real by conjugation symmetry. The enclosure at exactly ten includes the benchmark's volume-first accumulation sets by diagonal selection. Realizing every slope may require changing the coupling.

## 3. Prescribed sets

Uniformly for small $t$ and large $N,R$ near ten, the derivative belongs to $[a-\delta,b+\delta]$ throughout the segment from $\beta$ to $\beta+t/3$, for any preassigned $\delta>0$, by §2 and contradiction by sequences. Cauchy–Schwarz and (C2) give
$$
 (N^2V)^{-1}\log\mathbb E e^{N^2t X_i}
 \le3[f_{N,L}(\beta+t/3)-f_{N,L}(\beta)]+C(t^2+R^{-1}+N^{-1}).
$$
Choose $|t|>0$ small then $N,R$ large to bound this by $\sup_{v\in I}tv+2\delta|t|$.

For variable sources on one orientation apply [He’s (P2)][pressure]. The positive temporal kernels and spatial multipliers use Haar on $H_N$ and the Schatten exponent is the side length along the axis being repeated. Thus each marked face pays its own homogeneous price. For imaginary sources on one orientation rotate $\beta x_p+t_py_p$ to a real trace with coefficient $\sqrt{\beta^2+t_p^2}$. Round the rotation to a central $N$th root, paying at most $t_p^2/(2\beta)+\pi\beta/N$ per marked face. The twisted partition function is bounded by the untwisted one by (P6)'s proof, since these rotations act unitarily on $H_N$.

Hölder over six orientations now gives, for either real or imaginary parts $w_p$, all signs $\sigma_p\in\{-1,0,1\}$ and sufficiently small fixed $\lambda>0$,
$$
 \mathbb E\exp\left(N^2\lambda\sum_{p\in S}
 [\sigma_pw_p-\sup_{v\in J}\sigma_p v-2\delta]\right)\le1,
$$
where $J=I$ or $\{0\}$ respectively. Use $|t|=6\lambda$ and enlarge the rank threshold. The disjoint-copy argument of [§4][pressure] transfers this to translation-invariant Gibbs laws. Specifically pack order-volume many disjoint translates $g_j$ of this exponential into a large cube. Expand $\prod_j(1+\eta g_j)$, use the same bound for every subcollection, then compare densities at surface cost. Jensen and translation invariance give $\mu\log(1+\eta g)\le\log(1+\eta)$ after the volume limit. Divide by $\eta$ and send it to zero.

Maximize over signs by a union bound over $3^{|S|}$ assignments. With $\delta=\epsilon/8$, exponential Markov at threshold $\epsilon/2$ absorbs this factor at large rank. Add the two tails using $\operatorname{dist}(z,I)\le\operatorname{dist}(x,I)+|y|$.

## 4. Lower tails and adaptive selection

Fix $0<\epsilon<a-1/2$, using [He’s lower estimate][opposite]. Conditional on all other links, each link has Haar density at least $e^{-12\beta N^2}$ by the six incident faces. The bound persists under partial conditioning. Reveal the at most $4|S|$ relevant links in any order. Each reveal completes at most six faces. Under fresh Haar each has $\mathbb E|z_p|^2=N^{-2}$ by irreducibility. Thus the probability that **every** prescribed face satisfies $x_p\le1/2$ is at least
$$
 [(1-24/N^2)e^{-12\beta N^2}]^{4|S|}\ge e^{-CN^2|S|}.
$$
This proves sharpness in exponential order.

Among $F$ distinct prescribed candidate faces the probability that some $m$-subset violates the tolerance is bounded by $\exp(m\log(eF/m)-c_\epsilon N^2m)$ by (C1). Conversely greedily retain at least $F/21$ edge-disjoint candidates, since each face shares links with at most twenty others. Reveal these faces successively. The indicators of $x_p\le1/2$ dominate independent Bernoulli trials of probability $e^{-CN^2}$ by the one-link conditional bound on the last edge of each face and sequential uniform sampling. The independence here is only for the auxiliary trials. If $\log(F/m)/N^2\to\infty$, their expected independent count dominates $m$ by a diverging factor, so at least $m$ bad faces occur with probability tending to one. This identifies the scale, without fixing a critical constant or resolving planar uniqueness.

[he]: https://github.com/Greyyy-HJC/physics-commons/tree/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/
[pressure]: https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/pressure.md
[ranks]: https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/ranks.md
[order]: https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/order.md
[opposite]: https://github.com/Greyyy-HJC/physics-commons/blob/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10/opposite.md
