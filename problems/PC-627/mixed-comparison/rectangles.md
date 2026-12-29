# One fixed product of two boxes on many disjoint intervals

Use [Persistent](persistent.md) notation. The statement below strengthens
the conclusion about individual pairs. It permits the positions at
the two shapes to move **independently throughout the boxes**, and
the same boxes work on many disjoint intervals of levels. Write
$L=\lceil\log M\rceil$. All constants may depend on the two fixed
shapes and fixed exponents. No assumptions on critical counts or
length ratios are made.

## 1. Statement

Suppose $W_A^{\rm rev}(M)/W_B^{\rm rev}(M)\ge M^\lambda$ on a sequence,
and fix
$$
 \rho>0,\qquad \alpha,\nu\ge0,\qquad
 \max(\rho+\alpha,\nu)<\kappa<\lambda,\qquad p=\max(\alpha,\nu).
$$
For each sufficiently large $M$ on this sequence there is a **single**
product $Q'=U\times V$ of two lattice boxes in $\mathbb Z^3$ and a set
of centers $t=\sqrt s$ of original $\pi_{A,M}$ probability at least
$c L^{-C}$ with the following properties.

* Every side of both boxes has at least $M^\kappa/L^{C}$ sites.
  Each coordinate interval is at distance at least $M^\kappa/L^C$
  from zero and from the corresponding interval in the other box.
  In fact the latter distance is at least $c\xi_{B,i}(s)$ on axis $i$.
* For every such center put $I_A=t+[-1,1]M^\alpha g_A(t)$ and
  $I_B=t+[-1,1]M^\nu g_A(t)$. Then
$$
 \boxed{\quad
 \min_{b\in I_B,\ z\in Q'} R_B(b;z)
  > M^\rho \max_{a\in I_A,\ z'\in Q'} R_A(a;z'),\qquad
 |Q'|\min_{b\in I_B,\ z\in Q'}R_B(b;z)
       \ge c L^{-C}m_B(t).
 \quad}                                                       \tag{1}
$$
  The first and second sites of each ordered pair are specified by
  $z$ or $z'$. All four sites can be chosen independently.
* The set contains at least $c M^{\lambda-p}/L^C$ centers for which
  the unions $I_A\cup I_B$ are pairwise disjoint.

Moreover $Q'$ can be selected from a prescribed list of at most
$C L^C$ products independent of the models. The power $C$ on the
logarithm is inessential and can be large. The power on $M$ in the side
bound can approach $\lambda$ for any fixed $\rho+\alpha,\nu<\lambda$.
The proof for symmetric intervals uses [Shape (11)](shape.md).
With only the earlier one-sided estimates one obtains exactly the same
conclusions taking $I_A=[t,t+M^\alpha g_A(t)]$ and
$I_B=[t-M^\nu g_A(t),t]$.

## 2. Regularity between the coordinate coincidences

Consider one summand in $R$ or in its cross-product part $P$ from
[Persistent §1](persistent.md). Vary just one of the six coordinates
of $z=(x,y)$ over an integer interval $[l,r]$ of length $N=r-l$.
Assume the interval is at distance at least $2N$ from each of
$0,1,-1$ and the corresponding coordinate of the other site. Uniformly
in all subcritical temperatures, the summand on these integers admits
polynomial approximation of degree $k$ with absolute error $C 2^{-k}$.

Here are details for the cubic lattice. Use an infinite cylinder in
the chosen direction at $0<\beta<\beta_c$, with a finite free
transverse section containing
all sites. The symmetric one-layer transfer matrix is
$D T D$, where $D$ is diagonal with half the within-layer log weight
exponentiated, and $T$ is a tensor product of the two-spin matrices
$(\exp(K_i u v))_{u,v=\pm1}$. Their eigenvalues are $2\cosh K_i$
and $2\sinh K_i$. After division by its largest eigenvalue the
transfer matrix is a positive definite contraction $T_0$. Its entries
are strictly positive. Sending the two ends to infinity leaves the
same unit Perron vector at both ends. This follows by spectral
decomposition since positive end weights overlap that vector.

An insertion in a layer is a diagonal spin product of norm one.
Consecutive insertions have a factor $T_0^{\rm gap}$ between them.
In a moment with the moving spin in layer $n$, the changing factors
are at most two such powers, with exponents $n-a$ or $b-n$ for fixed
neighbouring layers. The order of insertions is unchanged on the
interval. A product of moments has the moving spin in only one factor.
Extending $n$ to the complex disk of radius $N$ about the midpoint
keeps all real parts of the gaps positive. Each power has norm at
most one by spectral calculus. Consequently the moment or product is
analytic and bounded by one there. Taylor truncation at degree $k$
costs at most $2^{-k}$ on the interval of radius $N/2$.
Products at the same layer among the fixed sites pose no problem.
Letting the transverse section exhaust the lattice gives the same
estimate by subcritical uniqueness. For instance the Taylor
coefficients in the rescaled variable are bounded independently of
the section, so take a converging subsequence for each fixed line
and degree. This proves the assertion also for fixed linear
combinations with bounded coefficients, also at $\beta=0$ by continuity.
In particular it covers
**differences** of $P$ at two temperatures.

Use the following consequence. Let $Q$ be a product of six integer
intervals, each satisfying the preceding gap assumption for every
choice in the other five. Write $N_i$ for their lengths and assume
$\min_i N_i\ge L^4$. If $f\ge0$ is $R$, $P$, or a nonnegative
increment of $P$, put $H=\max_Q f$ and $\varepsilon=M^{-100}$.
Then
$$
 \begin{split}
 H &\le C L^{12}|Q|^{-1}\sum_Q f+C\varepsilon,\\
 |f(z)-f(z')| &\le C L^2(H+\varepsilon)
                   \sum_{i=1}^6 |z_i-z'_i|/N_i+C\varepsilon.
 \end{split}                                                    \tag{2}
$$
Indeed choose $k=\lceil 200 L\rceil$ so the approximation error
is at most $\varepsilon$ for large $M$. On a line the approximating
polynomial has continuous supremum at most $2(H+\varepsilon)$
by rounding to the nearest integer and using
[Markov's polynomial inequality](https://fourier.math.uoc.gr/~mk/approx1011/carothers.pdf#page=63)
with derivative factor $2k^2/N_i$. The rounding term can be
absorbed because $k^2/N_i=o(1)$. This proves the second bound by
moving one coordinate at a time. From a maximum, moving at most
$c N_i/L^2$ on each coordinate leaves values at least $H/2$ if
$H$ exceeds a sufficiently large multiple of $\varepsilon$. Even
at a corner this includes at least $c' |Q|/L^{12}$ sites. Summing
proves the first bound. Nothing here assumes smoothness on a
coordinate coincidence plane.

## 3. Selecting the boxes

Use centers satisfying [Persistent (3)](persistent.md), of probability
$1-o(1)$. Abbreviate $m=m_B(t)$ and $\xi_i=\xi_{B,i}(t^2)$. Then
$t\gtrsim M^\kappa$, $t\le M^2$, and
$c t\le\xi_i\le t^2$ by [Planes](../fixed-ratios/planes.md).
At least a fixed positive fraction of $R_B(t)/m$ lies on pairs obeying
$$
 M^\kappa/L\le |x_i|,|y_i|\le 2\xi_i\log s,\qquad
 |x_i-y_i|\ge c_0\xi_i\qquad(1\le i\le3) .                     \tag{3}
$$
In fact we impose also $12\xi_i\le x_i\le13\xi_i$ and
$y_i\notin(x_i/2,2x_i)$ on every axis. Denote by $E_t$ the pairs
satisfying **both** these extra conditions and (3). By [Probes §1](probes.md),
before the lower coordinate cuts these pairs have a fixed positive
mass. Indeed the corner has $p_B$-mass bounded below by
[Profile (5)](../width-comparison/profile.md), the row estimate
applies separately to every $x$ there, and the upper tail deletion
costs $o(1)$ by [Persistent §3](persistent.md).
The separation now holds even with $c_0=6$. For the lower
cuts use $R_B(t;x,y)\le C G(x)G(y)$ and the plane mass bound.
For each coordinate and either site the cost is at most
$$
 C\frac{t}{g_B(t)}\,\frac{1+M^\kappa/L}{\xi_i}=O(1/L).
$$
It is essential here that $g_B(t)\gtrsim M^\kappa$.

Partition each signed dyadic range $[2^j,2^{j+1})$ of absolute
coordinates, $0\le j\le \lceil5\log_2 M\rceil$, into $L^2$
consecutive integer intervals as equal in size as possible, omitting
empty pieces. Keep signs separate. Take the sixfold product, giving
at most $C L^{18}$ boxes. They cover $E_t$. Any box meeting $E_t$ has
lengths at least $c M^\kappa/L^3$ and at most $C\xi_i/L$ on coordinates
in direction $i$. Each length is also $O(L^{-2})$ times its distance
from zero. In the first three coordinates the lengths are at least
$c\xi_i/L^2$. Thus the gap assumptions of (2) hold throughout these boxes
for large $M$. The total size of each box is at most $C M^{30}$.

For this center choose a box $Q$ meeting $E_t$ with
$\sum_Q R_B(t)\ge c L^{-18}m$. By (1) of
[Persistent](persistent.md) write, throughout the two intervals,
$$
 R_B(b)\ge R_B(b_+)-\Delta P_B,\qquad
 R_A(a)\le R_A(a_-)+\Delta P_A,
$$
where $b_+$ is the last endpoint for $B$ and $a_-$ the first for $A$.
The sums of $\Delta P_B,\Delta P_A$ are at most
$C m M^{\nu-\kappa}, C m M^{\alpha-\kappa}$, respectively.
By [Persistent (6)](persistent.md) and its proof,
$$
 \sum_Q R_B(b_+)\ge c' L^{-18}m,\quad
 m_B(b_+)\le 2m,\qquad
 m_A(a_-)\lesssim m M^{\alpha-\kappa} L^{3/2}.
$$
For the one-sided variant $b_+=a_-=t$ and these estimates are
immediate.

By (2), $\max_Q \Delta P_B=o(L^{-18}m/|Q|)$ and
$M^\rho\max_Q(R_A(a_-)+\Delta P_A)=o(L^{-18}m/|Q|)$.
The absolute approximation errors are harmless since
$\rho<\lambda\le1/2$, $m\gtrsim1$ and $|Q|\le C M^{30}$. Divide each
interval of $Q$ into $L^4$ almost equal integer pieces. In the product
$Q'$ containing a maximizer of $R_B(b_+)$, (2) keeps $R_B(b_+)$
above half its maximum. This proves (1), since $|Q'|\gtrsim L^{-24}|Q|$.
In particular the boxes work even when the maximum of the response
of $A$ is taken over **all of $Q$**. Each side of the first box
$U$ has at least $c\xi_i/L^6$ sites. Every pair in $Q'$ satisfies
$|x_i-y_i|\ge\max(|x_i|,|y_i|)/3$.

There are at most $C L^{42}$ possibilities for $Q'$. Choosing the
first admissible product in a fixed order is measurable, or one can
use the union over boxes satisfying the continuous response tests and
the geometric bounds. One choice therefore works on a set of centers
of probability at least $c L^{-42}$. Restrict further to a dyadic
range $G\le g_A(t)<2G$ at the cost of at most $C L$ in this bound,
using $c\le g_A(t)\le C M^2$. There the density in $t$ is bounded by
$$
 \frac{t^2}{W_A g_A(t)(M^2+t^4)}
       \le \frac{1}{2M W_A G}\lesssim M^{-\lambda}/G,
$$
since $W_A\gtrsim M^\lambda W_B\gtrsim M^{\lambda-1}$.
The retained set has Lebesgue measure at least $c G M^\lambda/L^{43}$.
A maximal selection with mutual distances greater than $4 G M^p$
has covering intervals of radius $4 G M^p$, proving the claimed
count and disjointness.

## 4. A comparison that remains open

It would suffice, in both orderings, to exclude even one such fixed
product on $M^\epsilon$ disjoint intervals with side lengths at
least $M^\epsilon$, gap $M^\epsilon$ and both interval half lengths
at least $M^\epsilon$, for arbitrarily small fixed $\epsilon>0$.
Indeed in a putative discrepancy use $\alpha=\nu=2\epsilon$,
$\rho=2\epsilon$, $\kappa=\lambda/2$ and $10\epsilon<\lambda$.
All these requirements would follow from (1)–(3). This test allows
one to choose the spatial positions at the two shapes separately.
We have no proof excluding these products. In particular regularity
of the position dependence does not by itself compare the normalizations
of the two models.
