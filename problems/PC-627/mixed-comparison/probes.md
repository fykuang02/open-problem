# A prescribed spin and a short list of individual partners

This note compares two coupling ratios using each model's own three
lengths. A pointwise comparison on identical lattice sites alone
could put one of the models far into its exponential tail.

At a large subcritical susceptibility $s$ use the notation of
[Persistent](persistent.md) and suppress $t=\sqrt{s}$. Thus
$$
 R(x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y),\quad
 m=\sum_{x,y}R(x,y)=sv,\quad v=2s\mathcal A_J(s),\quad
 p=G/s,\quad V=\prod_i\xi_i .
$$
Here $e_0$ is the symmetrized log-weight energy with coefficients
$J_i/2$. Let $L=\lceil\log s\rceil$ and $D(y)=\prod_i(1+|y_i|)$.
Choose **any** one lattice site satisfying
$$
                    12\xi_i\le x_i\le13\xi_i\quad(1\le i\le3).
$$
For example take the lower endpoints rounded upwards. Other orthants
follow by changing coordinate signs throughout.

There is an explicit list $\mathcal Y(x,s)$ of $O(L^9)$ lattice
sites made using only $x$ and $s$. For
$$
 \mathcal P_J(s;x)=\max_{y\in\mathcal Y(x,s)}
             \frac{D(y) R(x,y)}{2s G(x)}
$$
one has, uniformly for every such $x$,
$$
 \boxed{\qquad c_J L^{-3}\mathcal A_J(s)
 \le\mathcal P_J(s;x)\le C_J L^{12}\mathcal A_J(s).\qquad}      \tag{1}
$$
Both spins and their mutual separation are at least
$c s^{1/4}/L$ from contact. In fact every coordinate of the
separation is at least $x_i/2$. No sum over the positions of the
first spin is required in (1). The correlations are infinite-volume
inputs at the stated level.

## 1. A lower bound for every first site

Put $Q=R/m$. By [Shells (2)](../width-ratios/shells.md),
$$
 Q(z,y)=\tfrac12 p(z)p(y)\|Y_z-Y_y\|^2,\quad
 \sum pY=0,\quad \sum p\|Y\|^2=1,\quad Q_1=(p+r)/2,
 \qquad r(z)=p(z)\|Y_z\|^2.
$$
Both $p$ and $r=2Q_1-p$ are probabilities invariant under the three
coordinate sign flips. In particular $r$ gives at least $1/8$ to
the closed negative orthant. Define
$$
 H=\{y: y_i\notin(x_i/2,2x_i)\text{ for all }i\}.
$$
Then $r(H)\ge1/8$. By [Planes (1)–(2)](../fixed-ratios/planes.md),
$p(H^c)\le6e^{-6}<1/32$ since a removed coordinate is greater
than $6\xi_i$. Thus $Q(H,H)\ge 2Q_1(H)-1\ge 3/32$.
For **every** first site $z$, centering on $H$ gives
$$
 Q(\{z\},H)=\tfrac12 p(z)\sum_{y\in H}p(y)\|Y_z-Y_y\|^2
 \ge \frac{p(z)}{2p(H)} Q(H,H).
 \tag{2}
$$
Indeed the sum is minimized over possible reference vectors by
the conditional mean, and $Q(H,H)$ is $p(H)^2$ times the conditional
variance. Even if the second marginal were very concentrated near
some coordinate planes, (2) would hold.

Take $z=x$ and retain only $H_0=H\cap\{s^{1/4}/L\le\|y\|_\infty\le s^2\}$.
Since $R(x,y)\lesssim G(x)G(y)$, the loss is at most
$$
 C_J G(x)\big[(1+s^{1/4}/L)^2+s e^{-s}\big]=o(v G(x)).
$$
Use the weak cubic mass estimate of [Energy](../thermal-weight/energy.md),
$\xi_i\le s$, the plane tails, and $v\gtrsim_J\sqrt s$. Consequently
$$
              \sum_{y\in H_0}R(x,y)\ge c\,v G(x).
 \tag{3}
$$
Since $\sum_{\|y\|_\infty\le s^2}1/D(y)\lesssim L^3$, some such
$y$ satisfies $D(y)R(x,y)\gtrsim vG(x)/L^3$.

## 2. The list and the upper bound

Make the following partition on each coordinate, using $x_i$ for
the forbidden interval.

1. Keep the integer zero separately. For each sign, split the nonzero
   absolute values up to $s^2$ into dyadic ranges $[2^j,2^{j+1})$.
   Intersect with the allowed region, and split also at the threshold
   $s^{1/4}/L$ in absolute value. In each remaining consecutive piece
   subdivide into 128 consecutive parts as equal in size as possible,
   putting any longer parts first and dropping empty ones.
2. For each remaining interval $[l,r]$ of integers of length $N=r-l$
   include every site if $N\le 10^7 L^2$. Otherwise include the integers
   $l+\lfloor jN/(10^7 L^2)\rfloor$ for $0\le j\le10^7 L^2$.
   Use the product of these one-dimensional lists, keeping only the
   products inside $H_0$. Denote it by $\mathcal Y(x,s)$.

The numerical constant only makes the polynomial rounding bound
explicit. The list is an asymptotic bound on the number of distinct
spatial probes, with no claim of practical efficiency. There are
$O(L)$ intervals per axis, each contributing $O(L^2)$ sites.
On each product $D(y)$ varies by at most a factor eight. On any
nonsingleton interval sufficiently far from zero the distance to
$0,\pm1,x_i$ is at least twice its length, by the subdivision and
the forbidden interval. The short ranges near zero are singletons.
In the long intervals use the degree $k=\lceil200L\rceil$
approximation of [Rectangles §2](rectangles.md), now with $M=s$.
At fixed $x$ the continuous supremum of the polynomial in each line
is at most twice the maximum of $R$ on the product plus $2s^{-100}$.
Markov's bound shows that rounding the three coordinates of a
maximizer to the list costs at most half the maximum plus $C s^{-100}$.
Indeed the derivative on each line is bounded by $4k^2/N$ times
the product maximum plus the same factor times $s^{-100}$, and
the mesh distance is at most $2N/(10^7 L^2)$. Short intervals are
sampled exactly. As $D\le C s^6$ and $G(x)\gtrsim s/V\ge s^{-2}$
by [Profile (5)](../width-comparison/profile.md), the additive error
is negligible in (3)'s maximum test. This proves the lower bound in (1).

For the upper bound we prove a more general estimate. Write
$\mathscr D$ for all pairs of sites satisfying
$|z_i-w_i|\ge\max(|z_i|,|w_i|)/3$ on each axis. Then
$$
       \sup_{(z,w)\in\mathscr D}D(z)D(w) R(z,w)\lesssim L^{12}sv.
       \tag{4}
$$
First take $\max(\|z\|_\infty,\|w\|_\infty)\le s^2$.
Around each of the six coordinates $u$ take an interval of radius
$\lfloor |u|/128\rfloor$ if $|u|\ge10^9 L^2$, and otherwise keep
a singleton. All long intervals satisfy the gap condition of
[Rectangles §2](rectangles.md), even allowing the other site to
move inside its interval. Their lengths $N$ satisfy $N\ge10^7L^2$
for large $s$, enough for the same proof since $k^2/N\le1/2$.
A long interval contributes at least $c|u|/L^2$ to the count within
half the maximum, or the maximum is $O(s^{-100})$. A singleton
contributes one, at least $c(1+|u|)/L^2$. Thus the count is at
least $cD(z)D(w)/L^{12}$. Sum $R$ over those sites and use
$\sum R=sv$. The absolute error after weighting is $O(s^{-88})$.
For the exterior let $r$ be the larger radius. The plane tails and
the product bound give $D(z)D(w)R(z,w)\lesssim(1+r)^6s^2e^{-r/s}$
since $\xi_i\le s$. This is negligible when $r>s^2$.
This proves (4). For the original $x,y$ we have $D(x)\asymp V$
and $G(x)\gtrsim s/V$, which gives the upper bound of (1).

## 3. A comparison on independent spatial scales

For each shape fix a prescription for $x_J(s)$ in its corner and
use $\mathcal P_J(s)=\mathcal P_J(s;x_J(s))$. For any large fixed
$j_0$, [Windows §1](../width-ratios/windows.md) and (1) give
$$
 \log W_J^{\rm rev}(M)=
 \log\left(\sum_{j=j_0}^{\lfloor M\rfloor}
 \frac1{\mathcal P_J(j^2)}
       \int_{j^2}^{(j+1)^2}\frac{ds}{2(M^2+s^2)}\right)
       +O_J(\log\log M).                                      \tag{5}
$$
Here $j_0$ must be large enough for (1), and the omitted finitely
many cells have cost $O_J(M^{-2})$ in the original quadrature.
Thus the log-width question can be tested with $O(M\log^9 M)$
individual mixed covariances, given the three lengths, the matching
temperatures and the two-point functions at the prescribed sites.
The error term is a deterministic reduction error. It does not
bound the error of approximating the correlations by a finite graph.

In particular a width ratio at least $M^\lambda$ implies
$\mathcal P_B(s_B)/\mathcal P_A(s_A)>M^\rho$ throughout the
intervals of [Rectangles §1](rectangles.md) at its good centers,
allowing **arbitrary** prescribed first sites in the two corners.
Use the centers selected with $g_B(t)>M^\kappa g_A(t)$, the strictly
positive margin $\kappa-\rho-\alpha$ and [Shape (11)](shape.md)
to absorb the logarithmic losses in (1). The inequality also holds
for the one-sided intervals using just the upper bound for $g'$.
Different partners may maximize in the two lists. This conclusion
rules out an explanation based solely on mismatched spatial units.
A bound that actually excludes the discrepancy between the two
lists remains open.

There is a stronger spatial version. On the common product $Q'$ in
[Rectangles §3](rectangles.md) one has
$$
 \min_{b\in I_B,\,(x,y)\in Q'}D(x)D(y)R_B(b;x,y)
 >
 M^\rho\sup_{a\in I_A,\,(z,w)\in\mathscr D}D(z)D(w)R_A(a;z,w).
 \tag{6}
$$
Indeed $D(x)D(y)\gtrsim |Q'|$ by the dyadic construction, so the
left side is at least $c m_B(t)/(\log M)^C$ by the mass bound in
that note. For the right use (4) and
$\sup_{a\in I_A} m_A(a)\lesssim m_B(t)M^{\alpha-\kappa}
(1+\log M)^{3/2}$ as in [Persistent §2](persistent.md).
The strict margin absorbs all logarithms. Thus one can allow
**all** relative-coordinate scales at $A$ simultaneously, including
the matching corner for its own lengths. The weights in (6) are
geometric and independent of both coupling ratios.
