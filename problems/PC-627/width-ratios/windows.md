# Square grids and persistent separation of reverse returns

Consider the zero-field nearest-neighbour ferromagnetic Ising model on
$\mathbb Z^3$ with log weight $\sum_{z,i}\beta J_i\sigma_z\sigma_{z+e_i}$,
$\sigma_z=\pm1$, once per bond, at fixed positive shape $J$. Tune each
shape separately to susceptibility $s=\chi_J(\beta)>1$ below its
transition. Constants may depend on the fixed shapes. We make no
hypothesis on critical axial counts or on the existence of exponents.

Use the [conditional current chain](../signed-drift/kernel.md). Two
currents from roots at displacement $w$ have independently chosen sinks
with probabilities proportional to their respective spin two-point
functions. Write $A_J(w)$ for disconnection of the roots in their sum,
$P_{J,w}$ for the law of the sink displacement in random order given
disconnection, and
$$
 \mathcal A_J(s)=\sum_i J_i A_J(e_i),\qquad
 H_J(s)=1/\mathcal A_J(s),\qquad
 T_J(s)=\sum_{w\ne0}\sum_i J_i P_{J,w}(e_i).
$$
Here $A_J(w)$ denotes the probability, with $A_J(0)=0$. We generally
suppress the level on these spatial quantities. For $M\ge2$ put
$$
 w_M(s)=\frac1{2(M^2+s^2)},\qquad
 W_J=\int_1^\infty w_M H_J\,ds,\quad
 d\pi_J=\frac{w_M H_J\,ds}{W_J},\quad
 W_J^{\rm rev}=\int_1^\infty w_M/T_J\,ds .
$$
Thus $\pi_J$ is the **original** thermal probability. By
[Comparison (1)–(2)](../width-comparison/comparison.md), at $s\ge2$,
$$
 H_J(s)\asymp_J 1/T_J(s)\asymp_J 1/A_J(e_1),\qquad
 c_J\le H_J(s)\le C_J\sqrt{s}.
 \tag{1}
$$
The last bounds extend to $s=1$ by continuity and the independent-spin
value $\mathcal A_J(1)=\sum_i J_i$. At bounded levels $1/T_J\le H_J$.
In particular $c_J/M\le W_J^{\rm rev}\asymp_J W_J\le C_J/\sqrt M$.

Our main consequence in §2 is that if $W_A^{\rm rev}/W_B^{\rm rev}$
grows as a positive power, then on almost all the original thermal
mass of $A$ a power separation persists **for every pair of levels**
in a growing one-sided interval in $\sqrt{s}$. Sections 3–4 give
conditional probability experiments for these comparisons.

## 1. Relative quadrature error using only the upper curvature bound

Let $\tau=\sqrt s$ and
$$
 g_J(\tau)=\tau\mathcal A_J(\tau^2)=\tau/H_J(\tau^2).
$$
The two facts used below are
$$
 g_J\ge c_J>0,\qquad g'_J(\tau)\le 5\sum_iJ_i=:D_J.             \tag{2}
$$
Indeed, with primes on $\chi$ denoting inverse-temperature derivatives,
$\chi'=2s^2\mathcal A_J$ and
$\chi''\le4s\chi'\sum_iJ_i$ by
[Curvature (2)](../scale-control/curvature.md). Differentiating in the
level gives $d\mathcal A_J/ds=\chi''/(2s^2\chi')-2\mathcal A_J/s
\le 2\sum_iJ_i/s$. This proves (2) using $\mathcal A_J\le\sum_iJ_i$.
No bound on how fast $g_J$ decreases is needed.

For $0<h\le1$ set $\tau_j=1+jh$, $s_j=\tau_j^2$ and
$b_j=\int_{s_j}^{s_{j+1}}w_M(s)\,ds$. Then
$$
 \boxed{\quad \left|\sum_{\tau_j\le M/h} b_j H_J(s_j)-W_J\right|
             \le C_J h W_J .\quad}                              \tag{3}
$$
For each cell, (2) gives
$$
 \frac{H_J(s_j)}{1+C_J h}\le H_J(s)
      \le (1+C_J h) H_J(s_{j+1})\qquad(s_j\le s\le s_{j+1}).
 \tag{4}
$$
For example $g_J(\tau)\le g_J(\tau_j)+D_J h$, while the numerator
$\tau$ in $H_J$ only increases. Use the same argument from $\tau$
to $\tau_{j+1}$ for the other inequality. Also $b_j$ is the integral
of $\tau/(M^2+\tau^4)$ over a step of length $h$. The absolute
logarithmic derivative of this function is at most $3/\tau$. Hence
$b_{j-1}\le e^{3h} b_j$ for $j\ge1$. Summing (4) sandwiches $W_J$
between the infinite left sum divided by $1+C_Jh$ and that sum
times $(1+C_Jh)e^{3h}$. For discarded terms, (4) bounds the tail by
$C_J\int_{M/h}^\infty \tau^2/(M^2+\tau^4)\,d\tau\le C_J h/M$,
proving (3).

This uses $O(M/h^2)$ level values. For the particular step $h=1$ the
truncated sum still lies between constant multiples of $W_J$. In fact
the tail is $O_J(1/M)$ and the retained sum is at least $c_J/M$ by
$H_J\ge c_J$ and the coverage up to $s=M^2$. Thus for the signed test
one can use the integer squares up to $M^2$, replacing $H_J$ there
by any uniformly comparable quantity, including $1/T_J$ for $s\ge2$.
The first term can use $H_J(1)$. The $O(h)$ error in (3) concerns
the exact $H_J$ and $W_J$ only. This is quadrature in the level
variable and does not calculate any infinite-volume row.

## 2. Separation on an entire interval of independently chosen levels

For $\tau=\sqrt{s}$ drawn using $\pi_A(ds)$ and $q,z\ge1$, define
$$
 E(q,z)=\left\{\exists\, u,v\in[0,q]\colon\
 H_A((\tau+u)^2)\le z H_B((\tau+v)^2)\right\}.
$$
Then
$$
 \boxed{\qquad
 \pi_A(E(q,z))\le C_{A,B}\,zq\,W_B/W_A .
 \qquad}                                                       \tag{5}
$$
In fact $v$ can range over $[-zq,q]$ subject to $\tau+v\ge1$.
For $\tau<q$ use $H_A(\tau^2)\le C_A q\le C_{A,B}q H_B(\tau^2)$
to bound even the whole mass there. For $\tau\ge q$ a witnessing
pair implies $g_B(\tau+v)\le 2z g_A(\tau+u)$ since
$(\tau+v)/(\tau+u)\le2$. By (2),
$$
 g_B(\tau+q)\le 2z[g_A(\tau)+D_A q]+D_B(q+zq)
               \le C_{A,B}zq\,g_A(\tau).
$$
In the $\tau$ variable the thermal density is
$\tau^2/[W_A g_A(\tau)(M^2+\tau^4)]$. Consequently
$$
 \mathbb E_{\pi_A}\!\left[\mathbf1_{\{\tau\ge q\}}
              \frac{g_A(\tau)}{g_B(\tau+q)}\right]
 \le 16 W_B/W_A,
$$
by translating by $q$, since $\tau+q\le2\tau$. Markov's inequality
proves (5). All events are measurable by continuity.

Suppose along a sequence $W_A^{\rm rev}/W_B^{\rm rev}\ge M^\lambda$
for some $\lambda>0$. Fix $\delta\ge0,\ \rho>0$ with
$\delta+\rho<\lambda$. Apart from original thermal probability
$O_{A,B}(M^{\delta+\rho-\lambda})$, one has simultaneously
$$
 H_A((\tau+u)^2)>M^\rho H_B((\tau+v)^2)
 \quad(0\le u\le M^\delta,\ -M^{\delta+\rho}\le v\le M^\delta,\
                             \tau+v\ge1).                      \tag{6}
$$
By (1), this forces the same separation up to constants for reciprocal
reverse sums at levels at least two.

There is also a purely discrete implication. With step one and all
sufficiently large $M$ on that sequence, at least $c_{A,B} M^\lambda$
different integer squares $j^2$ satisfy
$$
 \inf_{s\in[j^2,(j+1)^2]}H_A(s)>
             M^\rho\sup_{t\in[j^2,(j+1)^2]}H_B(t)
 \quad(0<\rho<\lambda).                                        \tag{7}
$$
Indeed retain $1\le j\le M$ and write $b_{j-1}$ for the mass of that
cell. Where (7) fails, (4) implies
$H_A(j^2)\le C_{A,B} M^\rho H_B((j+1)^2)$.
Their contribution to the left sum multiplied by $M$ is at most
$C M^\rho M W_B=o(MW_A)$ by the adjacent weight comparison.
The retained sum multiplied by $M$ is at least $c M W_A$.
Every term is bounded above by $C M j^2/(M^2+j^4)\le C$ by (1).
Use $MW_B\ge c_B$ to finish. Constants can be decreased to omit
the first cell.

For each ordering of the shapes, it would suffice to prove for every
small $\epsilon>0$ and all sufficiently large $M$ that
$\pi_A(E(M^\epsilon,M^\epsilon))\ge M^{-\epsilon}$.
Indeed (5) would give $W_A/W_B\le C M^{3\epsilon}$.
We do **not** have such a lower bound for arbitrary shapes. The
conclusion (6) concerns a possible separation of two shapes and
permits concentration of the original thermal probability itself.

## 3. A reciprocal return weighted by the mass of its cell

At fixed $s\ge2$ use $x=e_1$, or any other nonzero starting point
for the fixed-level assertions. Suppress the shape and put
$$
 \mu(y)=P_x(y),\qquad r(y)=P_y(x),\qquad a=A(x).
$$
Set $r(0)=\mu(0)=0$. Strict positivity off zero and detailed balance
give $r(y)=a\mu(y)/A(y)$ there by
[Kernel §1](../signed-drift/kernel.md). Partition the lattice as in
[Short §1](../scale-control/short.md) into cells $C_b$ of integer sides
$\lceil L_i\rceil$, with $L_i=\max(1,\xi_i)$ for the three axial
exponential correlation lengths. Each coordinate interval starts at
$b_i\lceil L_i\rceil$. Write $n=|C_b|$, $m_b=\mu(C_b)$ and let $b(y)$
be the index of the cell containing $y$.

With $Y\sim\mu$, define
$$
 Z=\frac{m_{b(Y)}}{n\,r(Y)}.
$$
For some $\alpha>0$, uniformly over $s,x$,
$$
 \boxed{\qquad c\le \mathbb E[a Z]\le1,\qquad
                  \mathbb E[(a Z)^{-\alpha}]\le C .\qquad}     \tag{8}
$$
This uses one sampled displacement, a cell probability and a pointwise
return probability. It avoids both the cap and the logarithmic loss of
[Short (10)–(12)](../scale-control/short.md).

For the upper estimate,
$\mathbb E[aZ]=\sum_b (m_b/n)\sum_{y\in C_b} A(y)\le1$.
To rule out concentration at zero use [Short (7)](../scale-control/short.md).
For some $\eta>0$,
$$
 \sum_{y\in C_b}\mu(y)^{1+\eta}\le C n^{-\eta} N_b^{1+\eta},
 \quad N_b=\sum_k e^{-c\|b-k\|_\infty}m_k,\qquad \sum_bN_b\le C.
$$
Here $n\asymp\prod_i L_i$. Interpolate within each cell between
the displayed estimate and its mass $m_b$. For $t=\eta/(1+\eta)$
and $m_b>0$,
$$
 (n/m_b)^t \sum_{y\in C_b}\mu(y)^{1+t}
 \le (n/m_b)^t m_b^{1-t/\eta}
          (C n^{-\eta} N_b^{1+\eta})^{t/\eta}
 \le C' N_b.
$$
Thus $\mathbb E[(n\mu(Y)/m_{b(Y)})^t]\le C$. Since
$\mathbb E[1/A(Y)]\le C$ by
[Domination (1)](../thermal-weight/domination.md), Cauchy–Schwarz
gives the second estimate in (8) with $\alpha=t/2$. This proves the
remaining lower bound by Jensen.

Every fixed quantile strictly between zero and one is therefore between
constant multiples of $1/a$. Also for two independent copies at this
level, $Z_*=\sqrt{Z_1Z_2}$ obeys
$\mathbb E Z_*\asymp 1/a$ and $\mathbb E Z_*^2\le1/a^2$, by (8)
and independence. The second moment statement is conditional on
the level. No bound on a second moment of $Z$ is used.

For $x=e_1$, sample the level from the common law
$d\omega_M=w_M(s)\,ds/\int_2^\infty w_M$ on $[2,\infty)$. Then
$$
 \mathbb E Z\asymp_J \mathbb E Z_*\asymp_J M W_J^{\rm rev}.
 \tag{9}
$$
Indeed apply (8), (1) and
[Comparison (2)](../width-comparison/comparison.md).
The same fixed-level means may replace $H_J$ in the step-one sum
as described after (4). Evaluating the two probabilities in $Z$
is an extra input compared with just recording a success or failure.

## 4. A two-sided comparison with distinct levels and cellular resampling

Use $x=e_1$ and let all the quantities of §3 carry a shape index,
with arbitrary levels $s,t\ge2$ respectively for $A,B$.
Now use boxes $Q_{J,b}$ with sides $2\lceil L_{J,i}\rceil$, starting
at coordinate multiples given by $b_i\in\mathbb Z$. Write
$N_J=|Q_{J,b}|$ for the number of sites. Draw $Y\sim\mu_A$, find
its box index $b$, then take $U$ uniformly among the $N_B$ sites in
$Q_{B,b}$. Count a return from zero as having probability zero.
For the statistic
$$
 X_{AB}=\frac{N_B}{N_A}\frac{r_B(U)}{r_A(Y)}
$$
one has
$$
 \boxed{\quad
 \mathbb E[X_{AB}\mid s,t]\asymp_{A,B}\frac{a_B}{a_A}
                     \asymp_{A,B}\frac{H_A(s)}{H_B(t)} .
 \quad}                                                        \tag{10}
$$
This pairs spatial displacements in the two systems without requiring
any relation between their length scales. There is no multiplicative
loss depending on a ratio of axial lengths in (10). The explicit
volume factor is part of the observable.

In fact detailed balance gives the exact conditional mean
$$
 \frac{a_B}{a_A}
 \sum_b\left(\frac1{N_A}\sum_{y\in Q_{A,b}} A_A(y)\right)
       \sum_{u\in Q_{B,b}\setminus\{0\}}\frac{\mu_B(u)}{A_B(u)}.
 \tag{11}
$$
Every parenthesized average is between a positive constant and one.
In each first-coordinate interval at least half the sites have
$|y_1|\ge\lceil L_{A,1}\rceil$, since the intervals start at
multiples of twice that integer. There $A_A(y)\ge1-e^{-1/2}$ by
[Domination §3](../thermal-weight/domination.md). The other sums add
to a number between one and $C_B$ by the same inverse-moment bound
used in §3. This proves (10). A fixed bijection between the two sets
of box indices would work just as well.

For example, take $S\sim\omega_M$ and independently $T$ from $\pi_B$
conditioned on $T\ge2$. The normalizing integral on $[2,\infty)$
for $\pi_B$ is comparable to $W_B$ by (1), and similarly for $A$.
The factor $H_B(T)$ in the sampling density cancels in (10), giving
$$
 \mathbb E X_{AB}\asymp_{A,B}W_A^{\rm rev}/W_B^{\rm rev}.          \tag{12}
$$
This is a two-sided mean comparison. The sampling of $T$ still uses
a thermal law. Alternatively, in (6) use the two levels there in
**reverse** order for $X_{BA}$. At every such pair with both levels
at least two, and for $0<\rho'<\rho$,
$$
 \Pr\{X_{BA}\ge M^{-\rho'}\mid (\tau+v)^2,(\tau+u)^2\}
       \le C_{A,B} M^{\rho'-\rho}.
$$
This is a separate conditional probability bound for each pair.
It makes no simultaneous assertion about random draws at a continuum
of levels.

Finally, by the [signed identity](../thermal-weight/comparison.md)
at $M=2^{n+1}$,
$$
 2n\log 2\,D_n
 =\log\frac{W_A^{\rm rev}}{W_B^{\rm rev}}+O_{A,B}(1)
 =\log\mathbb E X_{AB}+O_{A,B}(1).
$$
One may also use the ratio of the two means in (9) or the ratio of
the step-one sums. None of these experiments bounds the log ratio by
$o(\log M)$ for general shapes. Universal critical powers remain open.
