# A one-sided curvature bound from the two source components

Take the zero-field nearest-neighbour Ising ferromagnet on $\mathbb Z^3$,
with spins $\pm1$ and a single log-weight term $K_j\sigma_z\sigma_{z+e_j}$
per undirected bond parallel to axis $j$. Write $\partial_j$ for varying
all bonds of this orientation together. At every positive subcritical
coupling vector, let $s=\chi$, $g_j=\langle\sigma_0\sigma_{e_j}\rangle$
and
$$
 t_j=\tanh K_j,\qquad
 c_j=\frac{1+t_j^2-2g_j t_j}{1+t_j}
     =\frac{1+t_j^2}{1+t_j}\,[1-g_j\tanh(2K_j)].
$$
In particular $0<c_j\le1-t_j$ by $t_j\le g_j\le1$. We obtain
$$
 \boxed{\quad
 \partial_j\partial_i\chi
 \le 4s\min\{c_j\partial_i\chi,\ c_i\partial_j\chi\}.
 \quad}                                                         \tag{1}
$$
In particular on $K=\beta J$ at a fixed positive shape, with
$J_\Sigma=\sum_j J_j$ and primes denoting $\beta$ derivatives,
$$
 \chi''\le 4\chi\chi'\sum_j J_j c_j
          \le 4J_\Sigma\chi\chi'.                              \tag{2}
$$
The bound controls a rapid **increase** in $\chi'$. This is the direction
needed to control how fast a peak in the inverse slope can end. We first
prove a finite-graph identity that keeps the sign of the energy term.

**Earlier bound.** [Camia, Jiang and Newman, Theorem 1](https://arxiv.org/pdf/2207.12247)
with the [corrected proof](https://arxiv.org/pdf/2611.09151) already gives
the version with both $c_i,c_j$ replaced by one. Indeed on the torus,
writing $u_4$ for the connected fourth cumulant of spins,
$$
 \partial_i s=2s^2+\sum_{x,y}u_4(0,e_i,x,y).
$$
The identity follows by separating the two cross products in the bond
covariance with the squared spin sum. Each $-u_4$ is nondecreasing in
the couplings. Thus $\partial_j\partial_i s\le4s\partial_j s$, and
interchanging the two derivatives supplies the other bound. This
argument also gives the monotonicity and the estimates below that
use only $J_\Sigma$. The improvement in (1) is the factor $c_j$
on the $\partial_i s$ term and its symmetric counterpart. Both stay
strictly below one as a fixed positive ray approaches its transition.

## 1. Copies in one source component

Work in a finite graph $V$ with positive edge couplings, using $U$ also
for the induced graph on any subset of its vertices. All boundaries are
free. Set
$$
 G_U(x,y)=\langle\sigma_x\sigma_y\rangle_U,\qquad
 s_U(x)=\sum_{y\in U}G_U(x,y).
$$
Use zero for entries with an endpoint outside $U$. Give a current $n$
weight $\prod_f K_f^{n_f}/n_f!$ with the prescribed odd-degree set
(sources), cancelling repetitions modulo two. The sourceless weight sum
is denoted by $Z_U$. The weight sum with sources $o,z$ is
$Z_U G_U(o,z)$ by expanding the spin weight with normalized counting
measure. In a pair of currents, conditional on the total multiplicities,
label the copies of every edge. Each admissible coloring by the two
currents then has the same weight. Switching colors along a path chosen
from the total changes both source sets by its endpoints. See
[Duminil-Copin and Tassion, Lemma 2.5](https://arxiv.org/pdf/1502.03050)
and the component restriction argument in
[Aizenman and Duminil-Copin, Appendix A.1](https://arxiv.org/pdf/1912.07973#page=49).

In $U$, choose $z$ with probability $G_U(o,z)/s_U(o)$, then take
independent currents with sources $o,z$ and $\varnothing$. Let $C$ be
the vertex set of the component of $o$ in the sum. Write $N_f(C)$ for
the total number of copies of $f$ inside $C$, zero if either endpoint
is outside. For $f=xy\subset U$ we claim
$$
 \mathbb E N_f(C)/K_f
   =D_f(o;U):=
   \frac{G_U(o,x)s_U(y)+G_U(o,y)s_U(x)}{s_U(o)},\qquad
 \Pr(x\in C)=\frac{G_U(o,x)s_U(x)}{s_U(o)}.                    \tag{3}
$$
Define $D_f=0$ if $f$ is not internal to $U$. The last probability
follows by switching $o,x$ on the event $x\in C$, since in the switched
pair with sources $x,z$ and $o,x$ the connection is automatic. This is
the random-sink version of [Appendix A.2, (A.10)](https://arxiv.org/pdf/1912.07973#page=50).

To count copies, temporarily fix the sink $z$ of positive weight.
Suppress $U$ and put
$$
 R=\operatorname{Cov}(\sigma_o\sigma_z,\sigma_x\sigma_y),\qquad
 P=G(o,x)G(z,y)+G(o,y)G(z,x).
$$
The mean total count on $f$ divided by $K_f$ is
$2G(x,y)+R/G(o,z)$ by differentiating the log normalizer
$\log[Z_U^2G(o,z)]$. Conditional on the source component including its
internal copies, the outside pair is sourceless on $U\setminus C$.
Its expected count divided by $K_f$, averaged over $C$, equals
$2\mathbb E G_{U\setminus C}(x,y)$.

Here is the cancellation between these two counts. In the pair with
sources $o,z,x,y$ and $\varnothing$, divide all weights by $Z_U^2$
and call the weight with all four marks in one component $L$.
Each component has an even number of marks. Switching the pair $x,y$
shows that $R$ is the weight with $x,y$ disconnected, hence the sum
of the two cross-pairing weights. Switching each cross pairing gives
$P=R+2L$. In the pair with sources $o,z$ and $x,y$, the connected
weight is also $L$. Its disconnected weight is
$G(o,z)\mathbb E G_{U\setminus C}(x,y)$, by keeping $C$ fixed and
changing the second current outside it from sourceless to $x,y$.
Thus
$$
 G(o,z)\big[G(x,y)-\mathbb E G_{U\setminus C}(x,y)\big]=L.
$$
These statements allow coincident marks, which always lie in the same
component and can be switched along a path of length zero.
Subtracting the outside count leaves $(R+2L)/G(o,z)=P/G(o,z)$.
Averaging over $z$ gives (3). Sinks in other connected components give
zero in the summed numerator because $x,y$ are adjacent.

## 2. Two disjoint source components

Take distinct roots $a,b$ in $V$, now with one independent random sink
at **each** root and a current from each root to its sink. Let $E$ be
the event that the roots are disconnected in the sum of the currents.
Write $C_a,C_b$ for their components on $E$ and set
$$
 H_a=V\setminus C_a,\qquad H_b=V\setminus C_b,\qquad
 H=V\setminus(C_a\cup C_b).
$$
With $S=\sum_{x\in V}\sigma_x$, switching as in §1 gives
$$
 R_{ab}=\operatorname{Cov}(\sigma_a\sigma_b,S^2)
       =2s_V(a)s_V(b)\Pr(E)>0.
$$
Indeed the two cross pairings sum equally over the ordered sinks.
Strict positivity also follows by taking each sink at its root and
both currents empty.

The two-component factorization at fixed labels also appears in
[A one-bubble inequality and non-Gaussian limits of the critical three-dimensional Ising model, §8.2 after (34)](https://hexagonmath.org/pdf/2612.01421v1#page=17).
Here we count copies in those components to differentiate the
disconnected mass and estimate its logarithmic derivative.

The unnormalized weight sum on $E$, summing over the sinks, is
$Z_V^2 R_{ab}/2$. Condition on $C_b$, including its copies and its
sink, under this law. The outside has precisely the law in §1 at
$a$ in $H_b$. The second current has no sources outside, the first
has both marks outside, all crossing edges have zero copies, and there
is no further constraint on $H_b$. This works also when a sink equals
its root. The corresponding statement holds with the roots interchanged.
After fixing both components, the outside pair is sourceless in $H$.
Differentiate the log weight sum on $E$ in the single edge coupling
$K_f$ and subtract $2G_V(x,y)$ for the normalization. Equation (3)
gives the exact identity
$$
 \boxed{\quad
 \partial_{K_f}\log R_{ab}
 =\mathbb E\left[
 D_f(a;H_b)+D_f(b;H_a)-2\big(G_V(x,y)-G_H(x,y)\big)
 \,\middle|\, E\right].
 \quad}                                                        \tag{4}
$$
The two conditional expectations of internal counts use different
conditioning sets. Only their sum of expectations is needed. The final
difference in (4) is nonnegative by GKS.

There is a quantitative deduction from edges touching the components.
In the single-component law of §1, for $f=xy\subset U$ put
$t=\tanh K_f$. GKS gives
$G_U(o,x)\ge tG_U(o,y)$, $s_U(x)\ge t s_U(y)$ and the reverse
inequalities with $x,y$ interchanged. For $r,v\in[t,1/t]$,
$(rv+1)/(r+v)\ge 2t/(1+t^2)$, by checking the corners after
cross multiplication. Using the ratios of these two pairs of entries
in (3), we obtain
$$
 \Pr(x\in C)+\Pr(y\in C)\ \ge\ \tanh(2K_f)D_f(o;U).
$$
If the row entries both vanish or $f$ is not internal, the right side
is zero. Apply this estimate on $H_b$ and $H_a$. The sum of the four
endpoint indicators is at most twice the indicator that $f$ touches
$C_a\cup C_b$, since the components are disjoint. On that event
$G_H(x,y)=0$. Consequently
$$
 \partial_{K_f}\log R_{ab}
 \le [1-G_V(x,y)\tanh(2K_f)]
       \mathbb E[D_f(a;H_b)+D_f(b;H_a)\mid E].                 \tag{5}
$$

## 3. Bulk derivatives

On a finite cubic torus of side at least three, with coupling $K_i$
on axis $i$, write $s$ for the common row sum. For any induced graph
$U$, $s_U(y)\le s$ by GKS. Summing $D_f(o;U)$ over the bonds parallel
to $j$ costs at most $2s$. This and (5) give a first factor
$1-g_j\tanh(2K_j)$. We can improve it by retaining the endpoint
probabilities in the line just before (5).

For a single root $o$ in $U$, set $Q_x=G_U(o,x)$ and $T_x=s_U(x)$
with the same zero extension. Write $t=t_j$ and $g=g_j$. By (3)
the expression
$D_f(o;U)-g[\Pr(x\in C)+\Pr(y\in C)]$
multiplied by $s_U(o)$ equals
$$
 Q_x T_y+Q_y T_x-g(Q_x T_x+Q_y T_y).
$$
It is nonpositive on an edge leaving $U$. For an internal edge with
$Q_x+Q_y>0$, divide by that sum. This gives an affine function of
$q=Q_x/(Q_x+Q_y)$, which lies in $[t/(1+t),1/(1+t)]$ by GKS.
At the right endpoint the function is bounded by
$$
 \frac{(t-g)T_x+(1-tg)T_y}{1+t}
 \le \frac{1+t^2-2gt}{1+t}\,T_y\le c_j s
$$
because $g\ge t$ and $T_x\ge t T_y$. The left endpoint interchanges
$x,y$, and zero rows contribute nothing. Summing over the orientation
uses $\sum_{f=xy\parallel j}(Q_x+Q_y)=2s_U(o)$.

In (4) the loss $2(G_V-G_H)$ dominates $g$ times the number of
endpoints touching the union of the two components, since that
number is at most two and $G_H=0$ on contact. Condition on $C_b$
and apply the estimate for root $a$ in $H_b$, then condition on
$C_a$ and use it for $b$ in $H_a$. This bounds $\partial_j\log R_{ab}$ by
$4c_j s$. By translation invariance
$\partial_i s=R_{0,e_i}$, as is seen by differentiating
$s=\langle S^2\rangle/|V|$. Thus we have (1) on the torus,
using equality of mixed partials for the other bound.

For clarity, one need only pass a **first** derivative to the limit.
Integrate the torus inequality
$\partial_j\log\partial_i s\le4s c_j$ on a small positive $K_j$
segment inside the disordered region. The torus row sums and the
first derivatives converge there with a uniform summable majorant.
Indeed, at a slightly larger subcritical upper corner choose a fixed
cube with the Simon–Lieb exit sum below $q<1$ by exponential decay.
The same cut works throughout the segment. Summation bounds the torus
row sum uniformly, and the row mass beyond periodic sup distance $n$
is at most $q$ times that beyond $n-l-1$ for cube radius $l$ and
$n>l+1$. The derivative with fixed roots $0,e_i$ has the two-product
bound $R\le P$ of §1 on each ordered pair of sinks, so the same tails
give convergence by local uniqueness. See
[Thermal §2](../fixed-ratios/thermal.md) and
[Currents §4](../fixed-ratios/current.md) for the cut and the
infinite-volume first derivative. It is strictly positive by the
nearest-neighbour variance term. Bounded convergence now passes the
integrated inequality. Differentiate it, using the locally summable
third cumulants in [Normals §2](../critical-comparison/normals.md)
for existence and continuity of the mixed derivatives. This proves
(1), and summing against $J_iJ_j$ gives (2).

## 4. An inverse-slope peak forces a temperature interval

Let $b(s)$ be the inverse of $\chi(\beta)$ on the disordered side.
Put $r(s)=\chi'(b(s))$, $q(s)=s/r(s)=db/d\log s$,
$d(s)=\beta_c-b(s)$ and
$$
 C(s)=\sum_j J_j c_j(b(s)J) .
$$
This coefficient is positive and nonincreasing. Both $g$ and $t$
increase weakly by GKS and the explicit formula for $t$. The two
partial derivatives of $c=(1+t^2-2gt)/(1+t)$ in $g,t$ are
$-2t/(1+t)$ and $(t^2+2t-1-2g)/(1+t)^2$, both nonpositive for
$t\le g\le1$. Apply this first to increasing $g$ and then to
increasing $t$. Equation (2)
implies $r'(s)\le 4sC(s)$ and hence for every $v\ge s>1$
$$
 r(v)\le r(s)+2C(s)(v^2-s^2).                                 \tag{6}
$$
In particular $2J_\Sigma s^2-r(s)$ is nondecreasing. The latter
quantity is twice $s^2$ times the $J_j$-weighted sum of connection
probabilities for nearest-neighbour roots by
[Currents (7)](../fixed-ratios/current.md).

For $1<L\le2$, integrate $1/r(v)$ over $[s,Ls]$ using
$v^2-s^2\le (1+L)s(v-s)$. This gives
$$
 \boxed{\quad
 b(Ls)-b(s)\ \ge\
 \frac{\log[1+2(L^2-1)C(s)s q(s)]}{2(1+L)C(s)s}.
 \quad}                                                        \tag{7}
$$
For example, if $sq(s)\ge s^\delta$ along a sequence for fixed
$\delta>0$, then $b(2s)-b(s)\gtrsim_{J,\delta}(\log s)/s$ there.
This also follows directly with $C(s)$ replaced by $J_\Sigma$ in
(6) and (7).

For the full distance to the transition there is a second convenient
bound. Put $A_0=r(s)/(2J_\Sigma s^2)\in(0,1]$, the mean disconnection
probability with the axis selected proportionally to its coupling.
Using (6) with $J_\Sigma$ and setting $y=v/s$ gives
$$
 d(s)\ge\frac{1}{2J_\Sigma s}\int_1^\infty
 \frac{dy}{y^2-(1-A_0)}
 =\frac{\operatorname{artanh}\sqrt{1-A_0}}
 {2J_\Sigma s\sqrt{1-A_0}}
 \ge\frac{\log(1/A_0)}{4J_\Sigma s}.
$$
Take the continuous limit at $A_0=1$. For the last inequality use
$\operatorname{artanh} z=\log(1+z)-\tfrac12\log(1-z^2)$.

For the original thermal law write
$f_M(v)=v^2/(M^2+v^2)$,
$W(M)=\int_0^{\beta_c} f_M(\chi(\beta))\,d\beta$ and
$d\pi_M=f_M(s)q(s)\,d\log s/W(M)$.
On a fixed band $aM\le s\le b_0M$ with $0<a<b_0<\infty$,
$b(2s)-b(s)\le d(s)\le W(M)/f_M(s)$.
Taking $L=2$ in (7) yields
$$
 \sup_{aM\le s\le b_0M}\frac{d\pi_M}{d\log s}
 \le \frac{\exp(C_{a,b_0,J} M W(M))-1}{6J_\Sigma a M W(M)}
 \qquad(aM>1).                                                 \tag{8}
$$
One may take $C_{a,b_0,J}=6J_\Sigma(b_0+1/a)$, since
$s/f_M(s)=s+M^2/s\le M(b_0+1/a)$ and the density is
$f_M(s)q(s)/W(M)\le q(s)/W(M)$.
Thus $M W(M)=O(1)$ bounds this density on every such band.
More generally $M W(M)=o(\log M)$ excludes mass on sets of log-level
measure $O(M^{-\epsilon})$ in the band, for each fixed $\epsilon>0$.
Unlike the local tilt estimate in [Box §3](../thermal-weight/box.md),
this criterion uses no correlation volume or heat increment. If
$M W(M)$ grows as a positive power, (8) alone gives no useful
exclusion. Neither the sign of $\chi''$ nor a comparison of the
thermal widths of arbitrary positive shapes follows from (1).
