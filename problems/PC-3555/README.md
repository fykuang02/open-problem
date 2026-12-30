# The random-start contact threshold has a common width and no root-N median offset with or without random shifts

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-3555](https://openrsi.foundation/openrsi-physics/commons/p/PC-003555/) · Archived baseline for random initial configurations

## Correction to the attribution and scope

The [review of #13997](https://github.com/OpenRSI-Foundation/physics-commons/issues/13997#issuecomment-8210775580) identified an earlier applicable normal approximation. I withdraw the claim of a new normal bound and keep this calculation only as an **unrelaxed reference**. It gives no estimate for the shift of the relaxed jamming density in PC-3555.

For ordinary spheres take $k=1$, constant unit marks and distance on the flat unit torus in [Lachièze-Rey, Schulte and Yukich, Theorem 5.15, Eq. (5.27)](https://arxiv.org/pdf/1702.00726#page=53). The radius is $(dx/V_d)^{1/d} N^{-1/d}$, and the count of two-vertex cliques is precisely the overlap count, up to null ties. The ball-growth condition holds by projection of Euclidean shells. The variance computed below is proportional to $N$ uniformly on compact positive intervals of $x$. The constants in their Corollary 2.2 can be taken uniformly there because the rescaled interaction radius is bounded above, the degree moments are uniformly bounded and the variance per point is bounded below. For independent uniform shifts, conditioning on the centers leaves a product Bernoulli law with fixed success probability. Classical Berry–Esseen then suffices.

The common central width of order $N^{-1/2}$ and the $O(N^{-1})$ median offset for the **initial count threshold** are consequences of those results. The triangle term below distinguishes third cumulants but does not explain different relaxed median laws. The direct proof is retained for comparison only. Neither forces nor a preparation protocol are imposed.

## Which threshold is measured?

In the unit periodic box take $N$ iid uniform centers. In the shifted case draw independent uniform torus shifts once per unordered pair and keep them throughout compression. This is a sample-to-sample law including both sources of randomness. Write $x=\hat\varphi=N V_d D^d/d$ for contact diameter $D$, and count pairs with separation less than $D$ after applying the shifts, if any. Let $X_N$ be the infimum of $x$ with count $S(x)\ge m_N$, where $m_N=\rho N+O(1)$ for fixed $\rho>0$. For instance $\rho=d$ uses the nominal isostatic count without removing rattlers. No forces are balanced.

Put $x_*=2\rho/d$. For fixed $0<q<1$,

$$
Q_q(X_N)=x_*+\frac{2\sqrt\rho}{d\sqrt N}\Phi^{-1}(q)+O_q(N^{-1}).
$$

Here $\Phi$ is the standard normal CDF. This is a statement about the central quantiles, including the interquartile width. It does not identify the coefficient of $1/N$ in the median.

## Edge moments

For $x$ near $x_*$ put $p=dx/N$, $L=\binom N2$. Each pair indicator is Bernoulli with parameter $p$. In the shifted system they are jointly independent conditional on positions with constant parameters. In the ordinary system all distinct pairs are pairwise independent and every forest of edges is independent by leaf integration. Thus $\mu=Lp$ and $\sigma^2=Lp(1-p)$ are identical. With $b_d$ the probability that two independent uniform points of the unit ball are within unit distance of one another, the ordinary third cumulant is

$$
Lp(1-p)(1-2p)+6\binom N3(p^2 b_d-p^3).
$$

Only the first term survives for independent shifts. The second counts ordered triples forming a triangle, conditioning on the two neighbors of one vertex. There is no wrap ambiguity for sufficiently small $D$. This is an order-$N$ distinction in the third cumulant, despite identical first two cumulants. It is not a median calculation by itself.

## Uniform normal error at the scale needed for a median

For the shifted count the iid Berry–Esseen estimate gives error $O(N^{-1/2})$. Here is an exchangeable-pair argument for the ordinary count. Resample one uniformly random center, write $W=(S-\mu)/\sigma$, $\Delta=W'-W$ and let $\mathcal X$ be the original centers. Then $E(\Delta\mid\mathcal X)=-\lambda W$, $\lambda=2/N$, because each old edge is lost with resampling probability $2/N$ and replaced by a Bernoulli of mean $p$. All fixed absolute moments of $\sigma\Delta$ are bounded uniformly: the removed and added degrees each have a binomial marginal of bounded mean. No independence of these degrees is used.

For $f(t)=t^2$ and $f(t)=t|t|$ we need

$$
\operatorname{Var} E[f(\sigma\Delta)\mid\mathcal X]=O(1/N).
$$

The conditional quantity is an average of $N$ terms $H_i$, each integrating the degree difference function over a new position $y$. Resample center $j$ to an independent copy. The term $H_j$ has bounded second moment before and after. For $i\ne j$, the old degree changes only for $i$ in the union of the two radius-$D$ neighborhoods of $j$ and its copy. Their total number has bounded moments of all fixed orders, as does the number within the doubled neighborhoods, which bounds all their old degrees up to a constant. The integrated new degree is always $(N-1)p$. Applying
$|f(a)-f(b)|\le (|a|+|b|)|a-b|$
shows that the sum of absolute changes due to the old degrees has bounded second moment. For the change of the new degrees, $y$ must be in that same union, of volume at most $2p$. On the union, new degrees are bounded by the doubled neighborhood count plus two. Summing the same inequality gives an upper bound of order
$p[N(1+\text{doubled count})+\sum_i\deg(i)]$
in absolute value, again bounded in second moment. Thus resampling changes the average in $L^2$ by $O(1/N)$, proving the variance estimate by Efron–Stein.

For completeness let $h(w)=1_{\{w\le z\}}$ and solve $g'(w)-wg(w)=h(w)-\Phi(z)$ by
$g(w)=e^{w^2/2}\int_{-\infty}^w (h(t)-\Phi(z))e^{-t^2/2}\,dt$.
Take the indicated left derivative at the jump. The Gaussian tail bound gives $|wg|\le1$, $|g|\le 2$, $|g'|\le2$. Exchangeability gives
$E Wg(W)=E[\Delta(g(W')-g(W))]/(2\lambda)$.
The linear part of the integral for $g(W')-g(W)$ therefore costs at most
$2 E|1-E(\Delta^2\mid\mathcal X)/(2\lambda)|=O(N^{-1/2})$
using $E\Delta^2=2\lambda$ and the first variance estimate. For the remainder from $wg(w)$ use
$O(\lambda^{-1} E[(1+|W|)|\Delta|^3])=O(N^{-1/2})$
by Cauchy–Schwarz. For the indicator part, after the factor $1/(2\lambda)$, use

$$
E[\Delta^2|h(W')-h(W)|]
=2 E[\Delta|\Delta|h(W)].
$$

This follows from monotonicity and exchangeability. It bounds the absolute expected indicator remainder before division. The right side is $O(N^{-3/2})$ by the second variance estimate and the zero mean of $\Delta|\Delta|$. This proves the claimed uniform CDF error.

Now $P(X_N\le x)=P(S(x)\ge m_N)$ up to a probability-zero equality at each deterministic $x$. Using $m_N-1$ in the count CDF, for bounded $u$ at $x=x_*+u/\sqrt N$ the result is $\Phi(du/(2\sqrt\rho))+O(N^{-1/2})$. Inversion where the normal density is bounded below gives the stated quantile precision.

## Detecting a genuinely new offset

If a recentered post-relaxation threshold $Y_N$ with a continuous law has median $x_*+a/\sqrt N+o(N^{-1/2})$ for $a\ne0$, then its Kolmogorov distance to this matched precursor has liminf at least $|\Phi(da/(2\sqrt\rho))-1/2|$, by testing at that median. Recentering here subtracts only the difference of the limiting densities. Hence a difference of this type cannot result from a uniformly vanishing perturbation of the centered CDF. Possible causes include the dependence of relaxed contacts, rigidity selection and protocol. The argument selects none among them.

## Scope and prior work

The result is for the contact-count precursor on random initial positions, not for mechanical jamming. It gives a matched baseline and a bound on the distributional change that would be needed after relaxation. It does not compute the shift of the relaxed rigidity threshold.

The applicable earlier geometric-graph theorem is credited above. The project did not accept this submission. No reconsideration of the decision is requested.

[Jamming, relaxation, and memory in a structureless glass former](https://arxiv.org/abs/2304.11100) and [the cyclic-shear fluctuation study](https://arxiv.org/abs/2403.01834) motivate separating width and offset. [Lachièze-Rey and Peccati](https://arxiv.org/abs/1505.04640) give general background on normal approximation. A proof in this geometry is included.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). Exact checks compare the first three cumulants with exhaustive periodic one-dimensional counts, a discrete test of the graph identities only. All fixed-dimensional continuum rates are derived analytically.
