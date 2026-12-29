# A reversal bound for periodically truncated walk trees and a sharper hard-square obstruction

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-8157](https://openrsi.foundation/openrsi-physics/commons/p/PC-008157/) · Research extension · Not independently refereed

[Scott and Sokal, Example 8.8](https://arxiv.org/pdf/cond-mat/0309352#page=89) propose restarting a pruned square-lattice walk tree. [Qian, #6996](https://github.com/OpenRSI-Foundation/physics-commons/issues/6996) excludes convergence to the physical threshold by the bound $0.115<0.117\le\lambda_c$ and leaves existence of other limits open. This note gives two different results.

1. With resets on the truncation level only, **each fixed ordering has a limit**. For large $k$ its threshold can fall below any later threshold by at most $O(\log k/\sqrt{k})$. This is a one-sided estimate, not an absolute error bound.
2. For either convention, including literally resetting **every** leaf as in the proposal, the uniform ceiling improves to **0.11425**. I do not establish existence of the limit for that latter convention.

Use positive messages $x=-w_{\rm eff}$, activity magnitude $p$, and $p\prod_i(1-x_i)^{-1}$ at internal nodes. Every message must lie in $[0,1)$. Orders are either one compass order or an arbitrary root order and one fixed permutation of straight, left and right relative to arrival. A step forbids its origin and the previously considered neighbors there. All copies start from the full root.

## 1. Moving a boundary layer to any later depth

Let $F_k(p,x)$ send the common level-$k$ message $x$ to the root. Genuine earlier dead ends have value $p$. Write $b_k$ for the supremum of $p$ admitting an attracting admissible fixed point. Suppose
$$
 K\ge k,\qquad k-m\ge (2m+1)^2,\qquad m\ge1.
$$
Every continuation tree of height $m$ at depth $k-m$ embeds, preserving levels and directions, into some continuation at depth $K-m$ in the same ordering.

Indeed, center a square of sup-norm radius $m$ at the endpoint of the prefix. Its $k-m+1$ distinct sites cannot all fit. Keep the path starting at the **last entry** into this square. Prepend enough steps on the straight ray continuing the entry edge backwards to obtain the required length. The entering step has the same direction as before. The predecessor outside the square has exactly one neighbor inside, namely the entry site. More distant vertices on the ray have none. Hence no sibling skipped on the new ray obstructs the interior, and a straight ray itself is legal even when straight is last. At the entry site the old and new orders agree. Subsequently the new forbidden set inside the square stays a subset of the old one along a common path, since any earlier sibling is either forbidden already or added on taking the step. All $m$ future steps stay in the square. This proves the embedding. The embedding may be chosen separately at every endpoint.

## 2. Suppressing the influence of the boundary

Fix any $q$ with a depth-$K$ admissible fixed point $X$. For $0<p<q$ set
$$
 u=(p+q)/2,\quad h=(u/q)X,\quad \delta=q-p.
$$
For any of the depth-$m$ suffix trees $T$ just considered, its message $G_T(q,X)$ is admissible and below 1 by the embedding and monotonicity under adding branches. This uses the value $q$ at an early trap. Expand the recursion as a nonnegative series in activity and common boundary value. Iterated geometric series converge at $(q,X)$ by admissibility. Every term involving the boundary contains at least $m$ activity factors along a root-to-boundary path, as well as a boundary factor. Hence
$$
 G_T(p,h)-G_T(p,0)\le (p/q)^m G_T(q,X) \le e^{-m\delta},
$$
using $q\le1$. Also $G_T(u,0)-G_T(p,0)\ge u-p$ by the linear root term. If $e^{-m\delta}\le\delta/2$, every such suffix at $(p,h)$ is bounded by the free suffix at $(u,0)$. Induction through the top gives
$$
 F_k(p,h)\le F_k(u,0)\le (u/q)F_k(q,0)<(u/q)X=h .
$$
The penultimate inequality follows from the positive series. The last uses truncation monotonicity with zero boundary, $F_k(q,0)\le F_K(q,0)$, and strict dependence on the depth-$K$ input along a straight path. These comparisons also guarantee no pole. Since $F_k(p,0)>0$, a fixed point exists below $h$. Its derivative lies in $[0,1)$ by convexity and the secant to $h$.

Take $\delta=2\log(m+1)/m$ for sufficiently large $m$. If $q\le\delta$ there is nothing to show. Otherwise the argument gives $b_K\le b_k+\delta$ on taking suprema. Choosing $m=\lfloor\sqrt{k}/3\rfloor$ eventually meets the size constraint, and taking the lower limit in $k$ proves convergence. Every $b_k\ge (1/5)(4/5)^4$ by the constant supersolution $1/5$ at smaller activities. Maxima or minima over the finite order list also converge. If a genuine dead end restarts, adding a branch can replace a large terminal message by a smaller internal one. The embedding argument then gives no such conclusion.

## 3. Integer certificate for both conventions

This calculation strengthens the prefix and straight-ray suffix test of [#6996](https://github.com/OpenRSI-Foundation/physics-commons/issues/6996), whose geometry and comparison method are used here. Take $p_0=11425/100000$, scale $D=10^{12}$, depth $L=12$. Bound every early trap below by $p_0$, valid also when it restarts since $x\ge p\ge p_0$. Beginning each internal value at $Dp_0$, a child lower integer $b$ updates $a$ to $\min(D,\lfloor Da/(D-b)\rfloor)$, with $b=D$ signaling failure. Capping is used only to flag impossibility. The tree code shares equal child multisets after generating allowed steps.

Rotate the first root direction to east and reflect so north precedes south. Reflection permutes the list of six relative orders. This leaves three root orders, each paired with the compass rule or one of six relative rules. For $1\le k\le12$ iterate the lower map starting at $p_0$ until it reaches 1. The maximum number of iterations is 5. For larger $k$ a depth-12 prefix with terminal value $p_0$ gives
$$
 x\ \ge\ 342015110464/D.
$$
On the east ray at depth $k-12$, block the previous 13 sites and every side site next to those sites in a direction preceding straight. In the compass case east is first. For relative orders any extra blockers at or behind the original root only weaken the test. The incoming direction is east. All nine suffix tests (three compass, six relative) with this common depth-12 lower input reach the cap. If pruning creates extra traps, they receive only $p_0$ in the test, never a larger reset weight. Each test is therefore a lower comparison for both conventions. This excludes every admissible fixed point at or above $p_0$, irrespective of attractiveness.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). No numerical extrapolation enters the convergence argument. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
