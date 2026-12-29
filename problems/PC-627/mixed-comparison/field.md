# A rooted bubble inequality and a sixth-cumulant comparison

Use the zero-field nearest-neighbour Ising ferromagnet on $\mathbb Z^3$
with log weight $\sum_{x,i}K_i\sigma_x\sigma_{x+e_i}$ and
$K_i=\beta J_i$, with $J_i>0$ fixed. Evaluate at a subcritical level
$s=\chi$. Write $B=\sum_x G(x)^2$ for the bubble including the origin,
$V=\prod_{j=1}^3\max(1,\xi_j)$ for the product of the three exponential
lengths with lower cutoffs, and $D_4=-\kappa(\sigma_0,S,S,S)$ with
$S$ the spin sum. In infinite volume a cumulant containing $S$ means
the sum over each such argument. Use the normalizations of
[Response (1)](../width-ratios/response.md)
$$
 A_i=\frac{\partial_i s}{2s^2},\qquad
 Q_i=Q_{6,i}=\frac{\partial_i D_4}{8sD_4},\qquad
 F=\frac{B V}{s^2}.
$$
The derivative varies every bond in direction $i$. For sufficiently
large $s$, with absolute constants,
$$
 \boxed{\quad
 c\min\{1,(F A_i)^{3/4}\}
 \ \le\ \frac{Q_i}{A_i}
 \le\ C F\big(1+\log(1/A_i)\big)^3 .
 \quad}                                                        \tag{1}
$$
The lower inequality $Q_i\ge c A_i^{7/4}$ also holds on finite
transitive graphs with a symmetry exchanging the two specified roots,
using the bond normalizations below. It strengthens the earlier lower
bound $c A_i^{5/2}$. The upper bound improves $Q_i\le1$ when the
right side of (1) times $A_i$ is small. No common exponent or
asymptotic relation among the lengths is assumed.

## 1. A fourth cumulant with one label fixed

On an arbitrary finite ferromagnetic graph $H$, write
$C(z,w)=\langle\sigma_z\sigma_w\rangle_H$,
$q_z=\sum_w C(z,w)$, $B_H=\max_z\sum_w C(z,w)^2$ and
$g_z=C(b,z)$ for a specified vertex $b$. Then for every $t>0$,
$$
 \boxed{\quad
 D_{4,H}(b)=-\kappa_H(\sigma_b,S_H,S_H,S_H)
 \ \ge\ \frac{t^3}{4B_H}\sum_{z:q_z\ge t} g_z,\qquad
 S_H=\sum_{z\in H}\sigma_z .
 \quad}                                                        \tag{2}
$$
In particular, put $d_H=\sum_z g_z q_z/q_b$. Then
$$
 D_{4,H}(b)\ge \frac{2 q_b}{27 B_H}\,d_H^3 .                   \tag{3}
$$
Indeed under the probability $g_z/q_b$ the tail of $q_z$ is bounded
by $\min(1,L/t^3)$ with $L=4B_H D_{4,H}(b)/q_b$. Its integral is
$3L^{1/3}/2$.

Inequality (2) is a specialization of
[Huang, Proposition 3.2](https://hexagonmath.org/pdf/2612.01421v1#page=7)
with the first mark $\sigma_b$, three sums $S_H$, and diagonal kernel
$\mathbf1_{\{q_z\ge t\}}/q_z^2$. We include the derivation to make
the constants and the application to deleted graphs explicit.
Retain one fixed mark $b$ in the four-colour calculation
of [Field counts §§3.1–3.3](../layer-comparison/field-counts.md#3-a-finite-graph-fourth-cumulant-inequality),
which follows [Huang's allocation inequality](https://hexagonmath.org/pdf/2612.01421v1#page=6).
The other three ordered marks range independently over $H$.
Use $E=\{z:q_z\ge t\}$ and count common visits with weight
$w_z=\mathbf1_E(z)/q_z^2$. At fixed four marks and fixed total edge
multiplicities, let $R_\pi$ count allocations of the two pairs in a
pairing $\pi$ to the first two currents, with two more vacuum currents.
Let $T$ count the allocations connecting all marks in the first two
currents. The sum $U$ of the weighted common visits in the two groups
(currents 1 and 3, currents 2 and 4) is independent of the pairing
by switching at each visit. Let $D_\pi^*$ be the sum of the squares
of the weighted visit counts. The same Cauchy–Schwarz step using
$R_\pi R_\rho\le T(R_\pi+R_\rho)$ for distinct pairings gives
$U^2\le T(D_\pi^*+D_\rho^*)$.

Use brackets for the weighted sum over the three free marks and edge
multiplicities, with each current normalized by its vacuum partition
sum. Switching at the common visit and the four-point identity give
$$
 [U]=\sum_{z\in E}g_z q_z,\qquad [T]=D_{4,H}(b)/2 .
$$
For two visits $z,w$, the group carrying $b$ contributes at most
$C(z,w)(g_z q_w+g_w q_z)$ after summing its other mark. The other
group contributes at most $2C(z,w)q_z q_w$. Both are the two-visit
bound [Field counts (10)](../layer-comparison/field-counts.md#31-two-colours).
Thus
$$
 [D_\pi^*]\le
 4\sum_{z,w\in E}C(z,w)^2\,g_z/q_z
 \le (4B_H/t)\sum_{z\in E} g_z .
$$
Combining these estimates in $[U]^2\le[T]\big([D_\pi^*]+[D_\rho^*]\big)$
proves (2), including a zero right side. This calculation allows
coincident marks and disconnected induced graphs.

## 2. Sinks after removing the first component

Let $\Lambda$ be a finite graph whose coupling-preserving symmetries
act transitively, with one symmetry exchanging distinct roots $a,b$.
Use $G,s,B,D_4$ on $\Lambda$ and define $A$ by
$2s^2 A=\operatorname{Cov}(\sigma_a\sigma_b,S^2)$. Write $8sD_4 Q$
for the derivative of $-\kappa_4(S)$ in the single bond $ab$.
For $a=0,b=e_i$ on the cubic torus these are $A_i,Q_i$.
Under the law $\mu_a$ choose a sink with probabilities $G(a,x)/s$
and take a current with these two sources and a vacuum current.
Let $C_a$ be the component at $a$ in their union, $H=\Lambda\setminus C_a$,
and set
$$
 L=\sum_{x,y\in\Lambda}(G(x,y)-G_H(x,y)),\qquad
 \ell=s^3/B,\qquad Y=s_H(b)/s .
$$
All induced quantities are extended by zero at missing sites. For
expectation under $\mu_a$, [Response (7)](../width-ratios/response.md#3-from-a-bond-to-the-integrated-sixth-cumulant)
and [Field (1)](../width-ratios/field.md) give
$$
 A=\mathbb E Y,\qquad
 4D_4 Q=\mathbb E[D_{4,H}(b)+6sYL],\qquad
 s\ell/4\le D_4\le12s\ell .                                    \tag{4}
$$
In particular $Q\ge\mathbb E[YL/\ell]/8$. The small-loss estimate
of [Response §2](../width-ratios/response.md#2-comparing-a-field-derivative-with-its-tangent)
is
$$
 \Pr(L\le u\ell)\le e(1296u)^{1/3}\qquad (u>0).                 \tag{5}
$$
It follows there by setting $h^2=1/(u\ell)$ in
$s\mathbb E\exp(-h^2 L)\le m'(h)\le(1296 B/h^2)^{1/3}$.

For any set $D$ invariant under the exchange symmetry with
$\sum_{z\in D}G(a,z)\ge s/2$,
$$
 \mathbb E\frac1s\sum_{z\in D}G_H(b,z)\ \ge\ A/4 .              \tag{6}
$$
Indeed take a current from each root to an independent random sink
and condition on the roots being disconnected. The first component
has law $\mu_a$ reweighted by $Y/A$, and the second sink then has
probabilities $G_H(b,z)/s_H(b)$ by
[Curvature §2](../scale-control/curvature.md#2-two-disjoint-source-components).
Thus the left side is $A$ times the second sink's probability of $D$.
This probability is unchanged by randomizing the order of the two
sinks. In that order the marginal dominates $G(a,\cdot)/(2s)$ by
[Domination (2)](../thermal-weight/domination.md#1-a-finite-graph-inequality-for-the-conditional-sink-law),
giving (6). One can assume the full graph connected, or take limits
from positive connections preserving the symmetry.

Suppose also $G(b,z)\le \lambda$ on $D$. For any $0<u\le1$ split
the left side of (6) into three parts.

* For $s_H(z)\ge s/2$, (2) with $B_H\le B$ bounds the contribution
  by $32\,\mathbb E D_{4,H}(b)/(s\ell)\le1536 Q$.
* For $s_H(z)<s/2$ and $L>u\ell$ the contribution is at most
  $\mathbb E[YL/\ell]/u\le8Q/u$.
* The remaining sites have $s_H(z)<s/2$ and $L\le u\ell$.
  There are at most $2L/s$ such sites for each deletion, since
  $L=\sum_z(s-s_H(z))$. Their total contribution is at most
  $2\lambda u\ell\Pr(L\le u\ell)/s^2$ by Griffiths monotonicity.

Consequently
$$
 A/4\le 1544 Q/u + C_0(\lambda s/B)u^{4/3},\qquad
 C_0=2e\,1296^{1/3}.
$$
Taking $u=\min(1,(AB/(8 C_0\lambda s))^{3/4})$ gives
$$
 Q\ \ge\ c A\min\{1,(AB/(\lambda s))^{3/4}\}.                  \tag{7}
$$
The choice $D=\{z:\max(G(a,z),G(b,z))\le4B/s\}$ works on every
such graph. The omitted $G(a,\cdot)$ mass is at most $s/2$ by
Cauchy–Schwarz and the definition of $B$. This proves the finite
$A^{7/4}$ bound.

For the lattice take $D$ outside the three pairs of strips
$|z_j-a_j|<\xi_j/64$ or $|z_j-b_j|<\xi_j/64$, excluding a site
if it belongs to any strip. Use periodic distances on the tori and
the fixed infinite-volume lengths at this subcritical point.
The [plane bound](../fixed-ratios/planes.md#1-results) gives omitted
probability at most $\sum_j 2(1/32+1/\xi_j)<1/2$ in the lattice
for large $s$. Coordinate monotonicity, summing over the rectangle
between $b$ and $z$, gives $G(b,z)\le64^3 s/V$ on $D$.
Both conditions thus hold on sufficiently large tori with
$\lambda=2\cdot64^3 s/V$. Indeed periodic pair rows converge in
$\ell^1$ in centered representatives by the uniform exponential
tail at each fixed subcritical vector, as in
[Response §3](../width-ratios/response.md#3-from-a-bond-to-the-integrated-sixth-cumulant).
The same reference passes the derivatives defining $Q,A$ to the
limit. This proves the lower bound in (1).

## 3. Localizing the loss for the upper bound

Still on a finite torus, define for any induced $H$
$$
 \Gamma_{H,C}(x,y)=G_H(x,y)-G_{H\setminus C}(x,y).
$$
For the random sink and double current in $H$ rooted at $b$ let
$C_b$ be its marked component. Then
$$
 0\le s_H(b)\,\mathbb E_{H,b}\Gamma_{H,C_b}(x,y)
 \le \tfrac12(G_H(b,x)s_H(y)+G_H(b,y)s_H(x)).                  \tag{8}
$$
This follows by summing the switching identity in
[Curvature §1](../scale-control/curvature.md#1-copies-in-one-source-component)
over the sink. The difference between the right and middle terms
is half the nonnegative covariance of $\sigma_b S_H$ with
$\sigma_x\sigma_y$ when all sites are present. Zero products at
absent sites are interpreted as zero without sampling there.
Summing the middle term over $x,y$ gives $D_{4,H}(b)/2$ by
[Response (3)](../width-ratios/response.md#1-deleting-a-random-component-at-positive-field).

By (4) we have $4D_4 Q=s\sum_{x,y}P(x,y)$ with the nonnegative
kernel
$$
 P(x,y)=6\mathbb E[Y\Gamma_{\Lambda,C_a}(x,y)]
         +2\mathbb E[Y\,\mathbb E_{H,b}\Gamma_{H,C_b}(x,y)] .
$$
Bound both losses by $G(x,y)$, or apply (8) separately in the two
graphs, using $Y\le1$ in the first term. This gives
$$
 P(x,y)\le
 \min\{8 A G(x,y),\ 3[G(a,x)+G(a,y)]+G(b,x)+G(b,y)\}.          \tag{9}
$$
For fixed $s$ the sum of the right side passes to the lattice.
Indeed $\min(v,\sum u_i)\le \sum\sqrt{v u_i}$, and the common
exponential tail of the pair rows makes each resulting double sum
uniformly summable, using variables $x-y$ and $x$ or $y$.

Write $d(x)=\max_j |x_j|/\max(1,\xi_j)$. On the lattice
$\sum_{d(x)>r}G(x)\le6s e^{-r}$ for large $s$ by the plane tails.
For $r\ge1$, Cauchy–Schwarz on shells $k<d(x)\le k+1$, of size
at most $C(k+1)^3V$, gives
$$
 \sum_{d(x)>r}\sqrt{G(x)}\le C\sqrt{sV}\,e^{-r/4},\qquad
 \sum_x\sqrt{G(x)}\le C\sqrt{sV}.
$$
On $d(x),d(y)\le 2r+1$ use the first bound in (9), costing at most
$C A s V r^3$ in the sum. Outside this region take the four square
root bounds just used for convergence. For each such product, either
$d(x-y)>r$ or the displacement in the other row has $d>r$, since
$a=0,b=e_i$. Thus the rest costs at most $C s V e^{-r/4}$.
Taking $r=1+4\log(1/A)$ and $D_4\ge s^4/(4B)$ proves the upper
bound in (1).

## 4. A remaining question about conditional component size

Under the two-source law conditioned on disconnection from §2,
write $m_b=\mathbb E[|C_b|\mid\text{disconnection}]$. Conditional
on the first component the expected size is precisely $d_H$ by
the one-visit identity [Curvature (3)](../scale-control/curvature.md#1-copies-in-one-source-component).
Therefore (3), (4) and Jensen's inequality yield on finite tori
$$
 \frac{Q}{A}\ \ge\ \frac{1}{648}\,(m_b/s)^3 .                  \tag{10}
$$
Here $m_b=\mathbb E[Yd_H]/A$, with $Yd_H=0$ if the second root
has been deleted. This also applies with the upper limit of $m_b$
along tori at fixed subcritical couplings. No infinite-volume law
for the conditioned components is needed.

For example, a lower bound $m_b\ge s^{1-o(1)}$ in that limit,
together with $F=s^{o(1)}$, would give $Q_i/A_i=s^{o(1)}$ since
$A_i$ is bounded below by a negative power of $s$ by
[Domination §3](../thermal-weight/domination.md#3-a-summable-bound-for-the-reciprocal-disconnection-probability).
The component-size bound has not been established. In the opposite
direction, $Q_i/A_i\le s^{-\eta}$ would require both
$F A_i\lesssim s^{-4\eta/3}$ by (1) and conditional mean component
size $O(s^{1-\eta/3})$ by (10). These results compare the two
responses within a fixed shape. They do not bound the ratio of
thermal widths at two arbitrary fixed shapes.

## 5. An obstruction to factoring the conditional size

An attractive way to estimate (10) would be to use a positive lower
bound on
$$
 \frac{\mathbb E_{\mu_a}[G_H(b,z)s_H(z)]}
      {\mathbb E_{\mu_a}G_H(b,z)\ \mathbb E_{\mu_a}s_H(z)}       \tag{11}
$$
for the distant $z$ in (6). Indeed
$s A m_b=\sum_z\mathbb E_{\mu_a}[G_H(b,z)s_H(z)]$ on the transitive
graph. Also $\mathbb E_{\mu_a}s_H(z)=s A(z-a)$, and in the lattice
limit $A(z-a)\ge1-\exp(-|z_j-a_j|/(2\xi_j))$ for any axis $j$ by
[Domination §3](../thermal-weight/domination.md#3-a-summable-bound-for-the-reciprocal-disconnection-probability).
Thus even a lower bound $s^{-o(1)}$ in (11) on those sites, uniform
along sufficiently large tori, would suffice. Such a bound cannot
follow from a constant-factor positive association valid for all
ferromagnetic graphs.

Here is a family where (11) tends to zero. First allow positive integer
vertex weights $w_x$ in the sink distribution and row sums, so that
the sink has probabilities proportional to $w_x G(a,x)$ and
$s_H(z)=\sum_x w_x G_H(z,x)$. Take vertices $0,1,2,3,4$, with
$a=0,b=1,z=4$. For an integer $n\ge2$ set $w_2=n^3,w_3=n^5$ and
all remaining weights to one. Put $\tanh K=1/n$ on bonds
$01,02,13,23,24$, and $\tanh K=1/n^2$ on $14$. There are no other
bonds.

At fixed graph size a pair is bounded below by the product of the
hyperbolic tangents along any connecting path and above by their sum
over simple paths, by GKS and the high-temperature expansion. In
particular $s_\Lambda(0)\asymp n^3$, with $G(0,3)\asymp n^{-2}$.
Each event $C_a=\{0,j,3\}$, $j=1,2$, has probability bounded below.
Retain a sink at $3$ and one copy each of $0j,j3$ in the first
current, with all other counts zero. The unnormalized weight
$w_3 K_{0j} K_{j3}\asymp n^3$ has denominator
$Z_\Lambda^2 s_\Lambda(0)\asymp n^3$. The event with $j=1$ leaves
$s_H(4)\ge n^2$, and the one with $j=2$ leaves $G_H(1,4)=n^{-2}$.
Thus the denominator in (11) stays bounded below by a positive constant.

For a nonzero numerator $C_a$ avoids both $1,4$. Its only possibilities
by connectivity are $\{0\},\{0,2\},\{0,2,3\}$.

* The first requires a sink at $0$ and has probability $O(n^{-3})$.
  Here $G_H(1,4)=O(n^{-2})$ and $s_H(4)=O(n^3)$ by the path bounds.
* The second requires a sink in $\{0,2\}$ and has probability
  $O(n^{-1})$. Here $G_H(1,4)=n^{-2}$ and $s_H(4)=O(n^2)$ since
  $G_H(4,3)=n^{-3}$.
* The third leaves $G_H(1,4)s_H(4)=O(n^{-2})$.

This makes (11) at most $O(n^{-1})$. For an exact realization with
ordinary unweighted sites, attach $2(w_x-1)$ leaves to each $x$ with
$\tanh K'=1/2$. After projecting a leaf sink to its parent, the
total relative sink weight there is $1+2(w_x-1)\tanh K'=w_x$.
Indeed the current on each leaf edge sums to $\cosh K'$ at even
parity and $\sinh K'$ at odd parity, with odd parity only for the
chosen leaf in the source current. The projected currents therefore
have the original five-site law with weighted sinks. Leaves cannot
join distinct core components. All leaves of a surviving parent
survive, each contributing $\tanh K'$ times its parent's correlation
to a surviving core site's row. Leaves left after deleting their
parent are isolated and contribute zero. Thus the three expectations
in (11) are preserved exactly at finite couplings. The examples are
inhomogeneous and do not refute the distant-site estimate on cubic tori.

## 6. Finite check

Run `python -I check_field.py` from this directory. [The program](check_field.py)
uses exact rational weights for $\exp(2K_e)$ and enumerates every spin
assignment in every induced graph of four examples. For each possible
root it tests (2) at all positive row sums, which include the strongest
threshold on each interval, and (3). It extracts the double-current
component weights by solving
$$
 Z_H^2 s_H(b)=
 \sum_{b\in C\subseteq H} w_b(C) Z_{H\setminus C}^2
$$
in increasing order of graph size, including $C=H$. Here each $Z$ uses
normalized spin counting measure. These weights give the actual
conditional size and loss in (8). The program checks them against the
spin formulas. For the transitive examples it obtains $Q$ independently
by differentiating $3\langle S^2\rangle^2-\langle S^4\rangle$ in the
bond. It checks (4), a relaxation of (5) with $e$ replaced by $3$,
(6)–(7) at all nonempty qualifying thresholds for the symmetric
correlation cut, (9), its sum and (10). There are 1,488 rooted graphs,
4,681 threshold tests for (2), and ten full-graph bond tests. A final
calculation tests (11) in the weighted example at five sizes. These
finite checks do not address the infinite-volume or asymptotic steps.
