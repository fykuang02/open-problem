# Optimal radius of the four-turn relaxation on the honeycomb lattice

Feng-Yuan Kuang (Huazhong University of Science and Technology). Research, writing and checks assisted by OpenAI Codex.

[PC-91572](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/) · [Parent note](../README.md) · [Exact certificate](check.py) · [Output](output.txt) · [Work summary](log.md)

**Partial result.** The infinite tree of nonbacktracking honeycomb walks forbidding five successive turns of one sign, but allowing other self-intersections, has adjacency norm $2.79580611246<D_*<2.79580611247$. The true simple-path tree could have smaller norm.

[Qian #15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854) gives the word expansion. [Titov #17860](https://github.com/OpenRSI-Foundation/physics-commons/issues/17860) already uses exactly this turn restriction with radius $14/5$ and obtains a much broader patch and parity expansion. The parent note used $2.796$. This supplement identifies the optimum for the relaxed tree by a matching lower bound. Neither the restriction nor the expansion is claimed as new. See also [Soga #15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861) and [Li #17895](https://github.com/OpenRSI-Foundation/physics-commons/issues/17895) for other methods.

## Exact reduction

The root has three children, each with two type-1 children. After that a type-$j$ vertex has one type-1 child (change turn sign) and also one type-$(j+1)$ child (repeat sign) if $j<4$. Define
$$
g_0(s)=0,\quad g_i(s)=1/(s-g_{i-1}(s))\quad (1\le i\le4),\quad F(s)=s+g_4(s).
$$
All denominators are positive exactly when $s>(1+\sqrt5)/2$. Successively one needs $s>0$, $s>1$, $s>\sqrt2$ and $s^4-3s^2+1>0$. Each $g_i$ for $i>0$ is decreasing and strictly convex there by differentiation. Since $F$ diverges at both ends, it has a unique minimum.

**Lower bound.** Write $A$ for adjacency of this relaxed tree. For real $z>\|A\|$, let $m_j$ be the root diagonal entry of $(z-A_j)^{-1}$ on the forward subtree of a type-$j$ vertex. These are positive by compression and the spectral theorem. Removing the parent separates the children. The Schur complement gives
$$
 m_j=(z-m_1-m_{j+1})^{-1},\qquad m_5=0.
$$
This includes type 1, whose opposite-turn branch has type 1 again. At $s=z-m_1$ we have $m_j=g_{5-j}(s)$ with all denominators positive. Hence $z=F(s)\ge\min F$. Let $z$ decrease to the norm.

**Upper bound.** Let $s_*$ minimize $F$. Assign weights starting from one at the root, with multiplier $0.81$ at depth one and $r_j=g_{5-j}(s_*)$ on entering type $j$. From depth two onward the weighted row ratio is $1/r_j+r_1+r_{j+1}=F(s_*)$ with $r_5=0$. At depths zero and one the ratios are $3(0.81)$ and $1/0.81+2r_1$, both below $F(s_*)$ by the bracket below. Restrict to each finite ball. Diagonal similarity bounds its spectral radius by $F(s_*)$. Finite support vectors suffice for the norm of a bounded self-adjoint operator by density, proving
$$
 D_*=\|A\|=\min_{s>(1+\sqrt5)/2} F(s).
$$

## Rational bracket and application

Set $l=2.044240$ and $u=2.044241$. Rational substitution gives $F'(l)<0<F'(u)$. Convexity and monotonicity of $g_4$ give
$$
 F(l)+(u-l)F'(l)\le D_*\le F(l),\qquad r_1\le g_4(l).
$$
The certificate checks the displayed decimals and initial rows with fractions. The largest row cost with [Titov's printed weights](https://github.com/DTitovAI/physics-commons-research/blob/62263388938422e9661979976f3ce075959f9c4b/pc-91572-patch/proof.md) is $249593/89250$. Even before rounding that cost to $14/5$, the new bound is smaller.

Every finite simple-path tree in a honeycomb patch embeds in this tree because five consecutive same-sign turns close a hexagon. By the matching-polynomial argument in the [parent note](../README.md), all matching roots are bounded in absolute value by $B=2.79580611247$. Use this $B$ throughout its Chebyshev formula, **including in the polynomial arguments**. The moment inputs are unchanged. At unit activity,
$$
 r=\frac{\sqrt{1+B^2}-1}{\sqrt{1+B^2}+1}<0.496129,\qquad
 |h-h_J|\le \frac{r^{J+1}}{(J+1)(1-r)}.
$$
Here $h_J$ keeps the constant and the first $J$ terms per vertex. The tail improvement is modest. Any spectral radius bound below $D_*$ must use more information than containment in this relaxed tree. No closed entropy value or precision record is claimed.

Run the certificate with Python 3 and the standard library from this directory using `python -I -B check.py`.
