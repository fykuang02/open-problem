# Pointwise retention of critical spin covariance under surface pinning

[3D Ising C5](https://openrsi.foundation/openrsi-physics/ising-3d/C5/) · [PC-90272](https://openrsi.foundation/openrsi-physics/commons/p/PC-090272/) · Research note, 30 December 2026.

The original question concerns the variance of one sum. [#4331](https://github.com/OpenRSI-Foundation/physics-commons/issues/4331) and the earlier result identified in [#9421](https://github.com/OpenRSI-Foundation/physics-commons/issues/9421) already cover that comparison. We study individual matrix entries, including pairs at opposite ends of the inner cube. Our result uses the scale estimates stated below from recent preprints. We do not assume any numerical values of exponents, a scaling limit, or a formula for the critical coupling.

The [two-replica proof](overlap.md) bounds the convolution by the endpoint covariance times a scale correction with logarithmic power below $1/2$. A winding path of free spins with all other spins fixed to plus gives a lower obstruction. [Exact checks](check_overlap.py) and [output](check_overlap.txt) cover the overlap identities through order five, the finite graph counts through six labels and the subdivided path geometry. Earlier, independent proofs by [Gaussian interpolation](joining.md) and [a block estimate](sharpen.md) give larger logarithmic powers. The [random-field application](disorder.md) gives quenched lower tails and a long-distance estimate. [Local independence](second-moment.md) improves this to a second moment under finite field variance, and a Gaussian upper tail of the logarithmic deficit for subgaussian fields.

The two theorems below use only the elementary binary observation argument after the spatial inputs. [Finite tests](check_joining.py) and [their output](check_joining.txt) check that argument and the heat expansion through order four, including repeated slots. The scripts cannot certify the spatial hypotheses or asymptotic bounds.

For arbitrary finite background fields, [the gradient estimate and Gaussian observation bounds](gradient.md) control the logarithmic change under a local field perturbation. The observation model includes a spin-dependent drift. The last section treats the separate independent-field problem. [Review notes](REFEREE-overlap.md) cover the overlap estimate and the deterministic step in the random-field proof.

## Statement

Let $Q_n(x)=x+[-n,n]^3\cap\mathbb Z^3$ for lattice centers, $Q_n=Q_n(0)$ and $|x|=\|x\|_\infty$. Use spins $\pm1$ at zero bulk field with log weight $\beta_c\sum_{\{x,y\}}\sigma_x\sigma_y$, counting nearest-neighbour edges once. Let $G(x)=\langle\sigma_0\sigma_x\rangle$ in the infinite critical state, $g(n)=G(ne_1)$ and $g(0)=1$. In $V=Q_{2n}$ use arbitrary exterior spins $\tau$ as in PC-90272, or free boundary. Set
$$
 C_\tau(x,y)=\langle\sigma_x\sigma_y\rangle_\tau
       -\langle\sigma_x\rangle_\tau\langle\sigma_y\rangle_\tau .
$$

**Theorem 1.** There is a constant $c>0$ such that for all $n\ge1$, all these boundaries, and all $x,y\in Q_n$,
$$
 \boxed{\qquad cG(x-y)\ \le\ C_\tau(x,y)\ \le\ G(x-y).\qquad}       \tag{1}
$$
This gives the corresponding two-sided bilinear comparison for any two **nonnegative** weight vectors in the inner cube, even with disjoint supports. In particular the original variance ratio is at least $c$. A general bounded ratio of densities yields a variance comparison by minimization over constants. That argument gives no entrywise lower bound on the covariance of two different variables.

**Theorem 2.** Add arbitrary site fields $\sum_{v\in V}h_v\sigma_v$ of either sign, allowing infinite fields as internal pins. Define
$$
 P(u)=\sum_{v\in V}G(u-v)\tanh|h_v|.
$$
For each finite $K$, (1) continues to hold with constants $c(K)>0$, $n\ge n_0(K)$, provided only
$$
 P(x),P(y)\le K\sqrt{g(n)} .                                     \tag{2}
$$
There is no test on the potential along a preselected path. A field of magnitude at most $K/(n^3\sqrt{g(n)})$ everywhere satisfies (2) with a constant multiple of $K$. So do up to $K/\sqrt{g(n)}$ internal pins at distance at least $\epsilon n$ from both endpoints, with a constant depending also on $\epsilon$. The points can be clustered. The scale cutoff in Theorem 2 matters since internal hard pins could disconnect a small system. Neither theorem compares arbitrary sign-changing bilinear forms.

## 1. Inputs and the initial short pairs

Here are the three spatial inputs. All constants are independent of the radii. We state the dependence explicitly since these inputs include recent preprint results.
$$
 \begin{gathered}
 G(z)\asymp g(|z|),\qquad
 c(R/r)^{p_-}\le g(r)/g(R)\le C(R/r)^{p_+}
        \quad (1\le r\le R),\qquad 1<p_-<p_+<3/2,\\
 m_R^+:=\langle\sigma_0\rangle_{Q_R,+}\le C\sqrt{g(R)} .
 \end{gathered}                                                 \tag{3}
$$
See [T. C. Huang, (3.9), (7.1), Theorem 14.8](https://hexagonmath.org/pdf/2612.02399v2) and [Li, Mei and Xia, (2.1), (3.25), Proposition 1.3](https://arxiv.org/pdf/2612.27027). The latter proposition uses a bubble bound. Here that bound follows by summing dyadic shells in (3), since $2p_+<3$. In particular, for $j=1,2$,
$$
 \sum_{z\in Q_{a n}}G(z)^j\le C_a n^3 g(n)^j                      \tag{4}
$$
for any fixed $a>0$. Distances below one in estimates are replaced by one. We only use (3) from the scaling theory.

For arbitrary real fields, [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2), followed by Griffiths monotonicity, gives the upper bound in (1). This bound also holds with any additional observations that amount to fields. FKG gives nonnegative covariance.

We recall the finite comparison from the [original proposal](https://github.com/DelicateNorman/ising-pinned-response/blob/724dbcfa7701cc247d4d9c8c3687ec7018685a27/comparison.md). If the absolute values of all fields are bounded by a nonnegative vector $H$, the covariance is bounded below by that at $H$. For clarity we give the proof. For two independent samples let $S$ be their agreement set. Conditional on $S$, the common spins on $S$ and first-copy spins on its complement are independent Ising systems at doubled couplings, the former with doubled fields and the latter with zero fields. The covariance equals twice the expected zero-field correlation in the complement, assigned zero unless both sites belong to it. This is decreasing in $S$. The weight of $S$ is proportional to the product of the two partition functions. At $H$ it is log-supermodular by the two Griffiths inequalities applied to active edges and fields, extending each system by omitted independent spins. The complement operation preserves this lattice condition.

The weight at the original fields divided by that at $H$ is decreasing in $S$. To see this, add a vertex to the agreement set and expand its incident edges and its field in hyperbolic functions. Each resulting product of old spins has expectation bounded in absolute value by its expectation with field $2H$, and the new hyperbolic coefficients are dominated in absolute value as well. The expectation comparison follows by a two-copy sum and difference expansion with fields $2H,2h$: both field coefficients $H\pm h$ are nonnegative, the two interaction terms have nonnegative coefficients, and at each site the sum and difference spins have nonnegative joint monomial sums. Expanding the sum or difference of the two spin products retains terms with coefficients of one sign. The partition factor of the complement cancels in the ratio. FKG at $H$ now proves the comparison. All pinning limits follow on the finite graph.

Take $H$ to be the all-plus exterior contribution plus $|h|$. Its two-spin expectation is at least $G(u-v)$. Indeed, in a larger free box increase couplings to wire the exterior together and use spin reversal for the common sign, then increase the nonnegative fields. Let $M(u)$ denote its mean. A field $t\ge0$ added at $v$ increases the mean at $u$ by
$$
 \frac{\tanh(t)\, C(u,v)}{1+\tanh(t)\langle\sigma_v\rangle}
 \le \tanh(t)G(u-v)
$$
using the law before the addition. The all-plus mean without the added fields is at most $C_0\sqrt{g(n)}$ on $Q_{\lfloor3n/2\rfloor}$ by (3) on a contained cube and boundary monotonicity. Consequently, on this larger inner region,
$$
 C_{\tau,h}(u,v)\ge G(u-v)-M(u)M(v),\qquad
 M(u)\le C_0\sqrt{g(n)}+P(u).                                  \tag{5}
$$
This alone handles short pairs. For a pair a macroscopic distance apart the subtraction can exhaust the lower bound.

## 2. Uniform third moments

Write $C$ for covariance under arbitrary fields on $V$, including the exterior contribution. For distinct sites $u,v,w$ put
$$
 T(u,v,w)=\mathbb E\prod_{z=u,v,w}(\sigma_z-\mathbb E\sigma_z).
$$
Let $d_z$ be the distance from $z$ to the other two sites. Then
$$
 |T(u,v,w)|\le C_1\prod_{z=u,v,w}\sqrt{g(d_z)}.                 \tag{6}
$$
Indeed take cubes centered at each of the three sites with radii $\lfloor d_z/4\rfloor$, intersected with the volume. To ensure no edge joins different cubes, condition outside the cubes for sites with $d_z\ge4$, including in that conditioning all the remaining marked sites. The retained cubes are disjoint and nonadjacent. Each conditional centered mean is bounded by the oscillation over boundary data. By [Ding, Song and Sun, Theorem 1.1](https://arxiv.org/pdf/2107.09243#page=2), the oscillation is at most the all-plus versus all-minus difference without fields. If a cube is clipped by the volume, fixed exterior contributions can first be included among the fields. Remove those fields by the same theorem, then enlarge the zero-field graph to the whole cube with plus boundary using Griffiths. This costs at most $2m^+_{\lfloor d_z/4\rfloor}$. The other centered factors are bounded by two. Conditional independence proves (6).

For $|u-v|\ge\rho n$ with fixed $\rho>0$, at least one of $d_u,d_v$ is at least $\rho n/2$. The other two distances are at least $\min(|w-u|,|w-v|,\rho n)$. Thus (4) gives
$$
 \sum_{w\in V} T(u,v,w)^2\le C_\rho n^3 g(n)^3 .                \tag{7}
$$
For repeated marks use $T(u,v,u)=-2\langle\sigma_u\rangle C(u,v)$ and the analogous identity for $v$. The resulting $O_\rho(g(n)^2)$ fits (7) by (3).

## 3. Joining two lower bounds without losing a power

**Lemma.** Suppose $a,b\in V$ and $Z\subset V$ has at least $\nu n^3$ sites. Assume
$$
 C(a,z),C(b,z)\ge \lambda g(n) \qquad(z\in Z)
$$
for constants $\nu,\lambda>0$. Then $C(a,b)\ge c(\nu,\lambda)g(n)$. This lemma holds for arbitrary fields.

Delete the sites of $Z$ within $\rho n$ of $a$ or $b$, taking $\rho$ small enough to leave at least $\nu n^3/2$ sites for large $n$. We only need the lemma for large $n$. At bounded $n$ one can instead use a single $z$ and FKG conditional on its spin, giving $C(a,b)\ge C(a,z)C(b,z)$.

In a deterministic order, observe one binary signal at each remaining $w$, independently given the spins, with
$$
 \mathbb P(Y_w=e\mid\sigma)=(1+e\alpha\sigma_w)/2,\qquad
 \alpha^2=\delta/(n^3 g(n)),\qquad e=\pm1 .
$$
Choose $\delta>0$ sufficiently small that $\alpha\le1/2$. Observing $e$ just adds the field $e\operatorname{arctanh}(\alpha)$ at $w$. Let $m,C,T$ now denote current conditional quantities. With $q=e\alpha/(1+e\alpha m_w)$ one observation gives exactly
$$
 C'(u,v)=C(u,v)+qT(u,v,w)-q^2 C(u,w)C(v,w),\qquad
 \mathbb E_{\rm past}q=0,\qquad
 \mathbb E_{\rm past}q^2=\frac{\alpha^2}{1-\alpha^2m_w^2}.       \tag{8}
$$
This follows by updating the pair moment and the two means separately. The notation for expectation here means conditioning on the past before the observation.

For a fixed pair at distance at least $\rho n$, the martingale sum of the middle terms up to any deterministic step has second moment at most $C_\rho\delta g(n)^2$. Indeed (6) and the repeated-index bound give deterministic pointwise envelopes whose squares sum as in (7), so we can use different fields at the different steps. The sum of the last terms in absolute value is bounded on every history by
$$
 4\alpha^2\sum_w G(u-w)G(v-w)\le C\delta g(n)
$$
by (4) and Cauchy–Schwarz. At every such step the expected absolute deviation from the initial covariance is therefore at most $C_\rho(\sqrt\delta+\delta)g(n)$.

Choose $\delta$ so this is at most $\lambda g(n)/8$. Just before observing $z$, both legs to that site are simultaneously at least $\lambda g(n)/2$ with probability at least $1/2$ by Markov's inequality and a union bound. The expected decrease of $C(a,b)$ in this step is at least $\alpha^2\lambda^2 g(n)^2/8$ by (8) and nonnegativity. Sum over the sites and use nonnegative final covariance. This gives
$$
 C(a,b)\ge \nu\delta\lambda^2 g(n)/16 .                         \tag{9}
$$
This argument controls the two legs on the same histories. Separate expectations of the two legs would not justify the product bound.

## 4. From short pairs to all bulk pairs

Take a large integer $m$ independent of $n$. We first work with $n$ sufficiently large depending on $m$. Put $r=\lfloor n/m\rfloor$. By (3) we may fix $b>0$ so that
$$
 G(u-v)\ge 8 b^2 g(r)\quad (|u-v|\le 4r).
$$
Call an inner site good when $P(u)\le b\sqrt{g(r)}$. Increase $m$ so that $(C_0+K)\sqrt{g(n)}\le b\sqrt{g(r)}$. Then $x,y$ are good, and (5) yields
$$
 C_{\tau,h}(u,v)\ge G(u-v)/2\quad
 \text{for good sites in }Q_{\lfloor3n/2\rfloor}\text{ with }|u-v|\le4r.  \tag{10}
$$
With no bulk field all sites are good. In that case it suffices to subdivide the segment joining $x$ to $y$ into $m$ pieces, taking small cubes of radius $r/16$ about the interior nodes.

Here is a construction for (2) that allows a concentrated field. For every integer $R\ge1$ and $a=x,y$, one has
$$
 \left(\frac{1}{|Q_R|}\sum_{z\in Q_R(a)}P(z)^2\right)^{1/2}
 \le C_2 P(a).                                                 \tag{11}
$$
Define $P$ by the same finite sum even outside $V$. For each $v$ with $|v-a|>2R$ the kernel in that sum is at most $C G(a-v)$ on the whole cube by (3). For $|v-a|\le2R$ its root mean square is at most $C g(R)\le C'G(a-v)$ by (4). Apply the triangle inequality in the normalized Euclidean norm. Thus the proportion above the good-site threshold in every such cube is at most
$$
 C K^2 b^{-2}g(n)/g(r)\le C'K^2 b^{-2}m^{-p_-}.                 \tag{12}
$$

Take $w$ uniformly in the real cube of radius $n/8$ about $(x+y)/2$. For $a=x,y$ and $1\le j\le m$ form the lattice patch of sites within $r/16$ of $a+(j/m)(w-a)$. Each patch is inside $Q_{\lfloor3n/2\rfloor}$, has at least $c r^3$ sites and lies in $Q_{\lceil 2jn/m\rceil}(a)$. The two last patches coincide. The center has density at most $C(jn/m)^{-3}$, so the probability of covering a fixed lattice site is at most $C r^3(jn/m)^{-3}$. By (12) the expected fraction of sites above threshold in each patch is at most $C'K^2 b^{-2}m^{-p_-}$. By Markov and a union bound, the probability that any patch has more than half its sites above threshold is at most $C''K^2 b^{-2}m^{1-p_-}$. Since $p_->1$, choose $m$ large enough to make this less than one. This use of a uniform auxiliary point proves existence and requires no sampling.

Fix such a broken line and keep the good sites of each patch. Start with $\{x\}$ and end at $\{y\}$, traversing the second half in reverse and using the common patch once. Adjacent sets have all their cross distances at most $4r$. Each intermediate set has at least $\nu_m n^3$ points. By (10) all adjacent pairs have covariance at least $c_1g(n)$. If this lower bound with a constant $c_j>0$ holds from $x$ to every point of the current intermediate set, apply the lemma with that set as $Z$ and $\lambda=\min(c_j,c_1)$ for each point of the next set. There are at most $2m$ steps. This gives $C_{\tau,h}(x,y)\ge c(K)g(n)$. If $|x-y|>4r$ then $G(x-y)\le C_mg(n)$, and if $|x-y|\le4r$ use (10) directly. This proves Theorem 2.

For Theorem 1 the finitely many small scales have a positive minimum. In a connected finite ferromagnet with positive bonds and finite fields the nearest-neighbour covariances are positive by conditioning on all other spins, using the strict two-spin inequality and FKG for the two increasing conditional means. Conditioning on a spin along a path gives $C(a,b)\ge C(a,z)C(b,z)/\operatorname{Var}(\sigma_z)$ by the same argument. The diagonal variances are positive as well. There are finitely many exterior patterns at each of these scales.

## 5. Consequences and scope

The comparison holds pairwise for different nonnegative tests. For disjoint nonempty sets of supports at separation comparable to $n$ it gives a lower covariance of order $g(n)$ times the two total weights. For one nonnegative weight vector, summation of (5) bounds the deficit of the variance relative to its infinite-volume value by the square of the weighted total of $M$. In particular, with no added field and on a subcube of radius $r$ within $Q_n$ this relative deficit is at most $C g(n)/g(r)\le C'(r/n)^{p_-}$ for $1\le r\le n$. This last short-scale estimate follows before the joining argument.

The density comparison in [Huang, Corollary 14.10](https://hexagonmath.org/pdf/2612.02399v2#page=78) permits much more general observables for a variance comparison. Its use in the original problem is discussed in [#9421](https://github.com/OpenRSI-Foundation/physics-commons/issues/9421). We do not infer a correlation bound by differentiating that comparison. Our use of recent preprints is confined to (3). Whether all the inputs can be dispensed with is a separate question.

## Research record

[Work log](log.md) · [Redacted trajectory](trace/README.md) · [Dated excerpts](trace/events.jsonl)

Run the finite tests from this directory with standard Python.

~~~text
python -I -B -OO check_joining.py
python -I -B -OO check_overlap.py
python -I -B -OO check_gradient.py
~~~
