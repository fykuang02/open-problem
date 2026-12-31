# The singular second term of the no-jump aging curve

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91103](https://openrsi.foundation/openrsi-physics/commons/p/PC-091103/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the analysis, comparison, writing and verification. Partial result for independent review.

## Statement

Write $a=\alpha\in(1/2,1)$, $b=1-a$, $d=2a-1$, $k=\sin(\pi a)/\pi$. On the tree in [#9716](https://github.com/OpenRSI-Foundation/physics-commons/issues/9716) let $S$ be the incident sum, $C$ the escape conductance, $C'$ an independent copy of $C$, and $D=\mathbb E C^b$. For the proposed persistence curve $F(r)=D^{-1}\mathbb E[C^b H_a(r S/C)]$, as $r=s/t\downarrow0$,
$$
 1-F(r)=\frac{k\,\mathbb E S^b}{b D}r^b
 -\frac{\sin(\pi a)}{\sin(\pi d)}\frac{\mathbb E (C+C')^{-d}}{D} r^a
 +o(r^a).
$$
The second exponent precedes the formal Taylor correction $r^{1+b}$. Even though the jump conductance can be very large, the extra escape conductance from a large edge saturates at a random value.

[Zhang and Cui, §17](https://github.com/DelicateNorman/aging-returns/blob/5f55d3512bca343603aa73f0f592696850da3127/proof.md) give the leading term. [#10580](https://github.com/OpenRSI-Foundation/physics-commons/issues/10580) gives a [proof for the whole range of time sequences](https://github.com/QingyunQian/OpenProblemHunter/blob/47d08175666f7424267a14d5b8723973888da8e4/problems/PC-91103-no-jump-aging-onset/proof.md). We analyze the tree formula directly. Its application to that walk is in successive limits, dimension first.

## Escape through the two ends

The marks at a vertex are Poisson with intensity $a z^{-1-a}dz$, independently across families. Root sum $S$ is finite with tail $O(x^{-a})$ at infinity by separating marks above $x$ and using Markov's inequality on the rest. Hence $\mathbb E S^b<\infty$ and $C\le S$.

Attach an independent descendant tree with root mark $z$ by an edge $z$ to the old infinite-mark root. Denote the downstream conductance by $D_z$ and the branch by $Q_z=zD_z/(z+D_z)$. Parallel addition at each finite wired depth and passage to the decreasing limit give $C+Q_z$. Couple all $z$ by keeping the descendants fixed. Above their maximum first-generation mark, finite almost surely, $D_z=C'$ exactly. Thus $Q_z\to C'$.

All negative moments of $C$ exist. To see this, choose $\epsilon\in(0,1)$ so that $\Pr(\mathrm{Pois}(\epsilon^{-a}/2)\ge2)>1/2$. A child independently has probability at least $1/2$ to support an infinite binary tree of descendants with marks above $\epsilon$, by induction on depth, continuity from above and finite branching after thresholding. On that event $D_1\ge\epsilon$ by equal current splitting. For $z\le1$, reducing the incident conductances to those for mark $z$ multiplies each by at least $z$, so $D_z\ge zD_1$. Thus $Q_z\ge z\epsilon/(1+\epsilon)$ on the same event. If $C<x$, no such child can have mark between $(1+\epsilon)x/\epsilon$ and one. Poisson thinning bounds this probability by $\exp(-c x^{-a})$ for small $x$.

## Extracting the correction

By the integral defining $H_a$ and Tonelli,
$$
 1-F(r)=\frac{k}{D}\int_0^r y^{-a}
 \left(\mathbb E S^b-J(y)\right)dy,\qquad
 J(y)=\mathbb E\left[S^b\frac{y S}{C+y S}\right].
$$
Use $S^b=\sum_z z S^{-a}$ and Poisson insertion (integrate a distinguished point against the intensity and leave an independent cloud). The insertion identity follows first on any finite intensity interval by conditioning on the point count there, then by exhaustion. With $u=yz$ this yields
$$
 y^{-d}J(y)=a\int_0^\infty u^{-a}\mathbb E\left[
 (u+yS)^{-a}\frac{u+yS}{C+Q_{u/y}+u+yS}\right]du.
$$
Here $S,C$ belong to the background cloud. At $u>1$ the integrand without $a$ is bounded by $u^{-2a}$. For $0<u\le1$, $y\le1$, it is bounded by $u^{-a}\mathbb E[(1+S)^b/C]$, finite by Hölder with $1<p<a/b$ for the numerator. This domination preserves the dependence of $S$ and $C$.

Consequently
$$
 \lim_{y\downarrow0} y^{-d}J(y)
 =a\,\mathbb E\int_0^\infty\frac{u^{-d}}{C+C'+u}\,du
 =\frac{a\pi}{\sin(\pi d)}\mathbb E(C+C')^{-d}.
$$
Integration uses $1-a+d=a$, giving the stated coefficient. No rate of convergence in cube dimension is inferred.
