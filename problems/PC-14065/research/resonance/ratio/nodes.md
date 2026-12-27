# An absolute integral and a node-only series for a finite positive amplitude

[Ratio definitions and identity (5)](README.md) · [Current normalization](../../advance/inverse.md)

Write $M,F,Z,r,y,D,x_n$ as in the linked ratio note. The target $r_*=3/4$ is dimensionless and differs from the sought prefactor $A$. This supplement removes the local supremum from the sufficient absolute integral test. It also gives an equivalent series using the discrete physical data. No monotonicity of the individual recurrence coefficients will be needed.

## 1. The test

Put $s_n=\log x_n$ for $n\ge1$, $d_n=s_{n+1}-s_n$, and $e_n=|r(x_n)-r_*|$. The following two hypotheses are equivalent.
$$
 \int_1^\infty |r(x)-r_*|\,\frac{dx}{x}<\infty
 \quad\Longleftrightarrow\quad
 \sum_{n\ge1}\big[d_n(e_n+e_{n+1})+d_n^3\big]<\infty.            \tag{1}
$$
Either condition suffices for $M(x)/x^2\to A\in(0,\infty)$, and thus for both node ratios and the physical transfer coefficient. Formula (6) of the ratio note then has an absolutely convergent exponent. We have not established (1) for the actual XXX sequence. We do not assert that an absolute error condition is necessary for $A$ to exist.

The cubic term controls the excursions **between** the two sampled endpoints. This series permits occasional larger node errors and requires no pointwise asymptotic rate in the depth $n$. Only $w_i,\ell_i$ and their finite sums enter each summand.

## 2. Controlling the derivative energy

Let $s=\log x$, $u(s)=r(e^s)-r_*$ and write primes for $s$ derivatives. The ratio identities give
$$
 r'=f(r,y)=2\sqrt{ry}-r(1+y),\qquad r'\le1 .
$$
If the absolute integral in (1) is finite, then $u\to0$. A deviation by a fixed amount either way remains at least half that size for a fixed interval to the left (upward deviation) or to the right (downward deviation). Section 3 of the ratio note therefore gives $y\to3$.

On each open interval between nodes, $y'=y(1-y)$ since the cumulative mass is constant. It follows that
$$
 u''= f_r f + f_y y(1-y)\ \longrightarrow\ 3/2, \qquad
 f_y(3/4,3)=-1/4 .                                               \tag{2}
$$
At a node $y$ jumps up, so $u'$ jumps down for all sufficiently large $s$. In particular $u''\le K$ in the distributional sense on a tail for a fixed $K>0$. Also $u'\to0$ using either one-sided derivative.

For completeness, the one-sided curvature control gives the energy estimate
$$
 \int_S^\infty |u'(s)|^2\,ds
 \ \le\ C_K\int_{S-1}^\infty |u(s)|\,ds                          \tag{3}
$$
for large $S$. Indeed the graph lies below its tangent plus $K$ times half the squared distance, by concavity after subtracting $Ks^2/2$. At a differentiability point evaluate this bound at $\phi(s)=s-u'(s)/(2K)$. We get
$$
 \frac{3}{8K}|u'(s)|^2\le u(s)-u(\phi(s)).
$$
The map $\phi$ has slope at least $1/2$ on the open intervals and only upward jumps. Its image for $s\ge S$ lies in $[S-1,\infty)$ for large $S$. Changing variables on each interval and using disjointness of the images gives (3).

Since $f_y$ is bounded away from zero near the limit, $|y-3|\le C(|u|+|u'|)$ there. Consequently the square term in identity (5) of the ratio note is integrable in $s$. The other term is absolutely integrable by (1). Thus $D$ tends to a finite real number. Since $y\to3$ and $r\to r_*$, $M(x)/x^2\to\exp(D(\infty))$ as claimed. In fact
$$
 |D(\infty)-D(e^S)|\le C\int_{S-1}^\infty |u(s)|\,ds
$$
for all sufficiently large $S$.

## 3. Proof of the series equivalence

Suppose first the integral is finite. By (2) we have $1\le u''\le2$ on every sufficiently late open node interval. On a gap of length $d=d_n$ let $I_n$ be the integral of $|u|$ there. Taking the second forward difference of step $d/4$ anywhere in the first half gives at least $d^2/16$. Integrating over the first half gives $4I_n\ge d^3/32$. Also the linear interpolant of $u$ differs from $u$ by at most $C d^2$ on the interval. Its absolute integral is between $d(e_n+e_{n+1})/4$ and $d(e_n+e_{n+1})/2$, by direct integration, including when the signs differ. These inequalities prove summability of the series.

Conversely the series implies $d_n\to0$. An excursion of $u$ by a fixed nonzero amount again persists on a one-sided interval of fixed length by $r'\le1$. The node gaps contained entirely in that interval cover at least half its length for sufficiently late excursions. Repeated disjoint excursions contradict the weighted endpoint sum, so $u\to0$. We again obtain $y\to3$ and (2). The interpolant upper estimate now bounds each $I_n$ by $d_n(e_n+e_{n+1})/2+C d_n^3$, completing (1).
