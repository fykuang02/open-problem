# Two-sided window corrections and lower-dimensional enclosures for the random plane wave

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-11717](https://openrsi.foundation/openrsi-physics/commons/p/PC-011717/). Related threads include [#4450](https://github.com/OpenRSI-Foundation/physics-commons/issues/4450) · [#4508](https://github.com/OpenRSI-Foundation/physics-commons/issues/4508).

Let $f$ have covariance $J_0(|x-y|)$ in the plane and $N(R)$ count its nodal domains contained in $B_R$. Take $\nu=4\lim \mathbb E N(R)/R^2$. I use [Denis Titov, #4450](https://github.com/DTitovAI/physics-commons-research/blob/7e5015b01b909ce5537fa80f7b6c2948a5163033/pc-11717-marked-circles/proof.md), especially Sections 5–7. Set $a=2.4048<j_{0,1}$ as certified there.

## Two window corrections

For $R\ge12$,
$$
 \frac{4\mathbb E N(R)}{(R-a)^2}\le\nu\le
 \frac{4(\mathbb E N(R)+R/\sqrt2)}{(R+a)^2}. \tag{1}
$$
Both denominators were $R^2$ in the uncorrected count. Almost surely the zero set is regular, and we count compact zero loops by the unique domain immediately inside each outer loop, as in #4450. The filled region $D$ inside any such loop has area at least $\pi a^2$ by Faber–Krahn applied to the enclosed nodal domain of Dirichlet eigenvalue one. Nested loops cause no ambiguity, as each has its own filled region.

For a loop entirely contained in the disk about a center $x$, the filled region is contained as well by convexity. The set $E$ of all such centers satisfies $D-E\subset B_R$. Brunn–Minkowski gives $|E|\le\pi(R-a)^2$ if $E$ is nonempty. Integrate the radius-$R$ count over centers in $B_T$. Contributing loops lie in $B_{T+R}$. Therefore $\pi T^2\mathbb E N(R)\le\pi(R-a)^2\mathbb E N(T+R)$.

In the other direction, the set of centers whose disk meets a particular loop has area **at least** $\pi(R+a)^2$. If the filled diameter is less than $R$, every open radius-$R$ disk intersecting $D$ meets the loop, since no such disk can fit inside $D$. Apply Brunn–Minkowski to $D+B_R$. Otherwise choose two points of the loop at distance at least $R$ (diameter is attained on the boundary of the closure). Their two radius-$R$ disks cover one whole disk plus the far half of the second, yielding at least $3\pi R^2/2\ge\pi(R+a)^2$.

For a loop contained in $B_{T-R}$ all these centers belong to $B_T$. A meeting loop which is not contained uses at least two crossings of the test circle, apart from tangencies of measure zero. The expected crossing count is $\sqrt2 R$ by the one-dimensional Gaussian zero intensity. Hence
$$
 \pi(R+a)^2\mathbb E N(T-R)\le\pi T^2(\mathbb E N(R)+R/\sqrt2).
$$
Divide both comparisons by $\pi T^2$ and send $T$ to infinity to obtain (1).

## Compressing the polynomial

Let $m\ge8$ be integral, $R=m^4$, $p=R+10m^2$, and put
$$
 \eta=(4m+2(p+1))p^4\,2^{-12m}.
$$
Write $u$ for a uniform unit vector and realize $f$ using two independent real isonormal Gaussian integrals of the real and imaginary parts of $\exp(iu\cdot x)$ with respect to normalized circle measure. In the expansion
$$
 e^{iRt}=J_0(R)+2\sum_{j\ge1}i^jJ_j(R)T_j(t),\qquad t=u\cdot x/R,
$$
truncate at $p$ and replace each retained Bessel coefficient by a rational within $2^{-12m}$. These rationals are computable by the defining power series, stopping in the decreasing alternating tail once its next term is small enough. Use the same Gaussian integrals for this polynomial $P$. Only even angular harmonics occur in the real integrand and odd ones in the imaginary integrand. In the real orthonormal trigonometric basis there are in total $2p+1$ independent standard Gaussian coordinates, and all spatial polynomial coefficients are algebraic linear combinations of them.

Here is an explicit simultaneous error estimate for the field and all unit directional derivatives through order two. By shifting the contour of the periodic integral for $J_j(R)$ by $i/m$ in the decaying direction,
$$
 |J_{p+k}(R)|\le \exp(R\sinh(1/m)-(p+k)/m)\le e^{-9m-k/m}
$$
using $\sinh h\le h+h^3$ for $0\le h\le1$. The Markov polynomial inequality applied twice bounds each of the indicated spatial derivatives of $T_j(t)$ by $j^4$ for $j\ge1$ on the disk (the chain factors are at most one). Since $4/p\le1/(2m)$, $(p+k)^4\le p^4e^{k/(2m)}$. Summing for $k\ge1$ costs at most $2m$ after the exponential weights. With $e^9>2^{12}$ the truncation costs at most $4mp^4 2^{-12m}$ and rounding costs at most $2(p+1)p^4 2^{-12m}$. Thus the standard deviations of all indicated differences are at most $\eta$ by isometry. This is below $1/16$ at $m=8$ and decreases thereafter since the polynomial factor has nonnegative coefficients and degree 20.

## Enclosure with finite inputs

Let $C_p$ count the compact zero curves of $P$ inside $B_R$. The comparison in Section 6 of #4450 applies with the new $\eta$. In detail, linear interpolation has joint value and gradient standard deviation in any unit coefficient direction at least $1/\sqrt2-\sqrt3\eta>1/2$, including the restriction to a tangential derivative on the boundary. The time derivative has standard deviation at most $\eta$, spatial derivatives through order two at most $1+\eta$, with boundary curvature adding at most $(1+\eta)/R$ to the second tangential bound. These are the rank and moment hypotheses of the interior and boundary event count there. Its transversality, conditional Gaussian bounds and local loop change estimate give
$\mathbb E|N(R)-C_p|\le24\pi R^2\eta$.
Consequently
$$
 \frac{4(\mathbb E C_p-24\pi R^2\eta)}{(R-a)^2}
 \le\nu\le
 \frac{4(\mathbb E C_p+24\pi R^2\eta+R/\sqrt2)}{(R+a)^2}.
$$
The algebraic coefficients and rank condition allow the same finite real-algebraic box integration as in Section 7 of #4450 (bound the count by $p^2$ off a null set). Width tends to zero. The leading number of Gaussian variables decreases from $8R$ to $2R$ along these radii. No practical runtime or numerical value of the nodal constant follows here.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
