# Retaining short infections improves the high-dimensional lattice gap bound

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91350](https://openrsi.foundation/openrsi-physics/commons/p/PC-091350/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

## Result and dependency

Write $D=2d$. With unit recovery rate and $\lambda$ per ordered nearest-neighbour arrow, for all sufficiently large $d$,
$$
 \lambda_p\le D^{-1}+3.70D^{-2},\qquad
 0\le\lambda_p-\lambda_1\le 2.70D^{-2}.
$$
The strict inequality $\lambda_1<\lambda_p$ is still open. The bound improves the leading gap constant $\mathrm e$ in the pending [#15965](https://github.com/gitchw/physics-commons-contributions/blob/a27ea8e50a427bb55340ce93c794ecf97c5d1694/pc91350/proof.md). We rely on its Theorem 2 for the dominated product density on a coordinate plane and §2 for $\lambda_1\ge1/(D-1)$. The new step is to evolve the product subset briefly and keep a centre and some of its infected neighbours together. A point reached by such an arrow can also connect **backwards in space** to its centre, as all sites are viewed in one time slice.

This concerns the original lattice. The [regular-tree comparison of Fernley and Jacob](https://arxiv.org/abs/2609.09972) uses a different geometry.

## Static subset of the stationary field

Take $\lambda=D^{-1}+3.70D^{-2}$, $\alpha=0.65$, $k=\lfloor\alpha d\rfloor$ and
$$
 L(\alpha)=-\frac{1-\alpha}{\alpha}\log(1-\alpha),\quad
 s=0.12,\quad q=e^{-s}.
$$
At time $-s$ the stationary field on the first $k$ coordinates dominates independent seeds of density $p_0=2.698L(\alpha)/D$ for large $d$, by the cited result (the limiting coefficient is $2.70L(\alpha)$). Couple these, independently of the future graphical marks. A site is clear if it has no recovery in the next $s$ time units. A centre is a clear seed, of probability $p=c/D$ for $c=2.698L(\alpha)q$. The site marks (seed, clear) are independent across sites. Each ordered edge independently carries an arrow with probability $r=1-e^{-s\lambda}\sim s/D$.

At time zero every centre is occupied, as is any clear site with an incoming arrow from a centre. Only this subset is used. Reserve $m=\lfloor0.0002d\rfloor$ coordinates of the plane as transverse coordinates. Slices indexed by $\mathbb Z^m$ have internal degree $B=2(k-m)$ with $B/D\to a=0.6498$. Use arrows only inside slices, so their marked configurations are independent.

## Growth inside a fresh slice

We prove that from a specified centre, for every fixed positive integer $K$ one can find $K$ distinct centres in its occupied component with probability at least $\gamma>0$ for all sufficiently large $d$ depending on $K$. The constant $\gamma$ is independent of $K$. Up to $K$ other sites may be excluded at arbitrary locations, with no other information exposed.

Explore centres in queue order, discarding repeated sites. A site mark is exposed only when specified below. At a centre $x$ proceed as follows.

1. Inspect all previously unexamined neighbours for site marks, ignoring exclusions. Enqueue centres. Among the remaining clear neighbours test the arrows from $x$. A success gives an occupied neighbour called a satellite. Denote by $Z$ the clear noncentres just inspected with no such arrow.
2. At every new satellite inspect all still unexamined neighbours and enqueue centres. These are connected through the satellite.
3. For each still unexamined $y$ adjacent to at least one $z\in Z$, test arrows $y\to z$ for all such $z$. Only if one succeeds inspect the site mark at $y$. Enqueue it if a centre. The corresponding $z$ is then occupied, so $x,z,y$ form a connection. No centre is enqueued twice.

All tests on fresh marks have their original laws. An arrow inspected in step 3 has target with already examined site mark. A later step 1 tests newly examined targets, and step 3 uses targets freshly examined at that same step 1, with different sources. Thus even the future outgoing arrows of newly found centres retain all independence needed here.

We detail the finite exploration limit. Up to any **fixed** number of processed centres the offspring counts converge, until extinction, to a Galton–Watson exploration with offspring law
$$
 U+\sum_{i=1}^V U_i+T,\quad
 U,U_i\sim\operatorname{Pois}(ac),\quad V\sim\operatorname{Pois}(a q s),
 \quad T\sim\operatorname{Pois}(a^2 q s c),
$$
all independent. In verifying this one may cap the total number of satellites by a fixed large number, then let it grow. Indeed each processed centre produces at most a binomial count with parameters $B,r$ under a coupling, uniformly tight.

Here is the control of collisions needed for these limits. Two distinct lattice sites have at most two common neighbours. Every full neighbour scan in steps 1–2 is at a distinct vertex, since centres are processed only once and a satellite is a freshly inspected noncentre. Earlier full scans therefore remove only boundedly many candidates from any new full scan under the cap. Earlier step 3 probes expose only $o(D)$ marks from any given new neighbour list with probability tending to one, even for an adaptively chosen list. Indeed, conditional just before a step 3, each candidate $y\ne x$ has at most two possible arrows into $Z$. Probe successes are independent across sources with probabilities at most $2r$. For each potential list the count is dominated by $\operatorname{Bin}(B,2r)$, whose probability of exceeding $\lceil\log D\rceil$ decays faster than any negative power of $D$ by the factorial moment bound. For a fixed number of processed centres every possible next list centre lies in a ball of fixed radius around the start, with only polynomially many sites. A union bound proves the assertion. In addition the total number of site marks inspected in each step 3 is $O_{\Pr}(D)$ by the same binomial bound over at most $B^2$ sources.

Consequently step 1 has $B-o_{\Pr}(D)$ trials with disjoint rare categories of probabilities $p$ and $(1-p_0)q r$. The multinomial limit gives $U,V$, and $|Z|/D\to aq$ in probability. Fresh step 2 scans give the independent $U_i$ by the same argument. In step 3 write $l_y$ for the number of neighbours in $Z$ of a remaining candidate. Before discarding sites there are $B|Z|$ incidences. Removing $x$ costs $|Z|$, and each other previously inspected or excluded site costs at most two. Therefore $\sum l_y=B|Z|+o_{\Pr}(D^2)$. The independent indicators of new centres have probabilities $p[1-(1-r)^{l_y}]$, with maximum $O(D^{-2})$ and sum converging to $a^2qsc$. This gives $T$. These conditional limits are constant on histories satisfying the stated size estimates up to errors tending to zero, so iteration for a fixed number of steps proves the claimed exploration limit, uniformly in the initial exclusions. No convergence for a growing exploration depth is needed.

The mean is
$$
 ac(1+2aqs)>1.0005
$$
by the rational check. The limiting process survives with probability $\sigma>0$ by the generating function criterion. The probability to find at least $K$ centres therefore has liminf at least $\sigma$ since this test needs at most $K$ processed centres. Take $\gamma=\sigma/2$.

## Passing to an infinite component

Condition initially on the origin being a centre and on finding $K$ connected centres there, of positive probability. Retain a deterministically ordered list of $K$ of them. Consider paths in the transverse lattice with each step adding one standard basis vector. On entering a fresh slice test the translated list in order until the first centre is found. It is nearest-neighbour adjacent to a previous centre. Ignore all earlier failed sites and apply the slice construction to this centre. Thus each step of a fixed path can pass with conditional probability at least
$$
 h=\gamma[1-(1-p)^K].
$$
Different transverse paths need not induce the same list on the same slice. For the argument thin each successful test (including construction of its new list) to conditional probability exactly $h$ using a fresh uniform variable per path prefix, with the retention factor $h$ divided by the actual success probability given its input list. This randomized restriction is only for the proof.

For two paths of length $n$, expose slices in levels of increasing transverse coordinate sum. Distinct slices at a level use independent random variables and at a common slice joint success is bounded by one marginal $h$. Hence the probability both paths pass is at most $h^{2n-I}$ where $I$ counts common levels after the start, including coincidences following an earlier split. If $N_n$ counts passing paths then
$$
 \mathbb E N_n=(mh)^n,\qquad
 \frac{\mathbb E N_n^2}{(\mathbb E N_n)^2}\le \mathbb E h^{-I},
$$
where on the right the paths are independent uniform oriented walks.

Their difference returns to zero after the start with probability $f_m\le m^{-1}+O(m^{-2})$. Indeed let $R=|m^{-1}\sum_{j=1}^m e^{i\theta_j}|^2$ for independent uniform angles. Expanding powers gives the coincidence probability at step $l$ as $\mathbb E R^l$. Now $\mathbb E R=1/m$ and $\mathbb E R^4\le4!/m^4$ by matching the lists of indices. Also $\mathbb E(1-R)^{-2}$ is uniformly bounded for $m\ge6$. Average the complex mean over all six-element submeans and use convexity of $(1-|z|^2)^{-2}$. For six angles the only singularity is at alignment, where after fixing the first angle the integrand is at most a constant times inverse fourth power of distance in five variables. Thus Cauchy–Schwarz bounds $\mathbb E[R^2/(1-R)]$ by $O(m^{-2})$, proving the return bound.

Choose fixed $K$ so large that $\lim mh=0.0001\,\gamma K c>2$. For large dimensions $f_m<h$, so the total number of returns has geometric tail $f_m^j$ at level $j$ by restarting at returns. The second moment ratio is consequently bounded uniformly in $n$. Cauchy–Schwarz gives positive probability of passing paths of every length by nesting. Their occupied connections reach unbounded transverse distance from the origin. This proves the percolation bound. The cited survival lower estimate now gives the gap bound.

The proof gives no explicit onset dimension. It depends on the pending product-domination estimate in #15965 and does not assert a matching lower estimate for the gap.

## Commons records consulted

- [Proposal #13177](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177)
- [Prior submission #15965](https://github.com/OpenRSI-Foundation/physics-commons/issues/15965)
