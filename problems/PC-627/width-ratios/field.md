# The nonlinear field scale and a two-sided bound on the integrated fourth cumulant

Take the nearest-neighbour Ising model on $\mathbb Z^3$ with coupling
$\beta J_i$ in direction $i$ and a uniform log-weight term
$h\sum_x\sigma_x$, as in [Field counts](../layer-comparison/field-counts.md).
The $J_i$ are arbitrary fixed positive numbers. At a subcritical inverse
temperature $\beta=b(s)$ write $s$ for the zero-field susceptibility,
$G_s$ for the zero-field row, and $m_\beta(h)$ for the magnetization.
Define
$$
 \mathcal B_s=\sum_x G_s(x)^2,\qquad
 D_{4,s}=-\sum_{a,b,c}u_4(0,a,b,c),\qquad
 h_*(s)=\sqrt{\mathcal B_s/s^3},
$$
where $u_4$ is the zero-field fourth spin cumulant. The bubble
$\mathcal B_s$ includes the origin. It uses the **subcritical** correlations
at all distances.

For every finite $s\ge1$,
$$
 \boxed{\qquad
 \frac{s^4}{4\mathcal B_s}\le D_{4,s}\le\frac{12s^4}{\mathcal B_s},
 \qquad
 1-\frac{m_{b(s)}(h)}{sh}\asymp
 \min\left(1,\frac{h^2s^3}{\mathcal B_s}\right)\quad(h>0).
 \qquad}                                                        \tag{1}
$$
The constants in the second comparison are absolute. Thus the field
where $m_{b(s)}(h)/h=s/2$ is comparable to $h_*(s)$. Both estimates
also hold on any finite transitive zero-field ferromagnetic Ising graph
with invariant couplings, with magnetization measured after turning
on the field. We prove the estimates there first.

For attribution, [Huang, Theorem 1.1](https://hexagonmath.org/pdf/2612.01421v1#page=2)
gives a stronger lower constant $(3-\sqrt3)/4$ on the lattice in
any dimension and on finite translation-invariant tori. The upper bound below specializes the prediction
and capacity arguments of [Huang, Theorem 4.6](https://hexagonmath.org/pdf/2612.02399v1#page=29)
and [§7.3](https://hexagonmath.org/pdf/2612.02399v1#page=55)
to a uniform source on the whole graph. See also the revised
[Theorem 3.1](https://hexagonmath.org/pdf/2612.02399v2#page=19) and the proof of
[Proposition 5.2, (5.5)–(5.8)](https://hexagonmath.org/pdf/2612.02399v2#page=36).
These are preprints.
We give the finite-graph details to separate the inputs from spatial
estimates for the isotropic critical lattice.

## 1. A uniform source and the cost of deleting a set

On a finite graph $V$ of order $n$, write $G$ for the correlation
matrix, $G(f,g)=f^TGg$, $U=\mathbf1/n$ and $a=G(U,U)=s/n$.
Here $s$ is the common row sum and $B$ the common squared row norm.
For $S\subseteq V$, extend the free pair $G_{V\setminus S}$ by zero
at deleted sites. Use the capacity
$$
 \mathrm{cap}(S)=
 \max_{\lambda\ge0,\ \mathrm{supp}(\lambda)\subset S,\ \lambda\ne0}
 \frac{(\sum_i\lambda_i)^2}{G(\lambda,\lambda)}
$$
with value zero for the empty set. Positive definiteness follows from
full support of the spin law. We will use
$$
 0\le L(S):=G(U,U)-G_{V\setminus S}(U,U)
 \le a^2\mathrm{cap}(S).                                       \tag{2}
$$

Here is a proof, following [positive prediction](https://hexagonmath.org/pdf/2612.02399v2#page=19).
On the rectangle of edge strengths $0\le K\le K^0$, with $K^0$ the
given couplings, minimize the mean square of
$W=\sigma(U)-\sigma(\lambda)$ over the nonnegative cone on $S$,
including zero, where $\sigma(f)=\sum_i f_i\sigma_i$.
Write $R(K)$ for the minimum. The minimizer is unique and continuous
by uniform positive definiteness on this compact rectangle. At the
optimum $z_i=\langle W\sigma_i\rangle_K$ satisfies $z_i\le0$ on $S$
and $\lambda_i z_i=0$. Thus $R=\sum_i U_i z_i$. Comparing the values
at the respective minimizers for two nearby couplings gives
$$
 \partial_{K_{ij}}R=\operatorname{Cov}_K(W^2,\sigma_i\sigma_j)
 \le 2z_i z_j.
$$
Indeed [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243)
bounds the covariance of spins $i,j$ in the signed tilt by $\exp(tW)$
by its zero-field value. The second derivative at $t=0$ is the left
covariance minus $2z_i z_j$, with coefficients of $W$ held fixed.

Maximize $R(K)-\epsilon\sum_e K_e$ on the rectangle for $\epsilon>0$.
At every positive edge of a maximizer the derivative of $R$ is at
least $\epsilon$ by variation downwards. Hence in each connected
component of positive edges with at least one edge the $z_i$ have
the same strict sign. Components meeting $S$, including isolated
vertices of $S$, contribute at most zero to $\sum_i U_i z_i$.
The rest contribute at most $G_{V\setminus S}(U,U)$ by independence,
zero means and Griffiths monotonicity. Comparison with $K^0$ and
$\epsilon\downarrow0$ gives $R(K^0)\le G_{V\setminus S}(U,U)$.
Optimization on each ray in the cone at $K^0$, where $GU=a\mathbf1$,
gives $R(K^0)=a-a^2\mathrm{cap}(S)$. This proves (2), its first
inequality following from Griffiths.

## 2. Two vacuum currents and one marked current

Use the switching convention of [Field counts §3.1](../layer-comparison/field-counts.md#31-two-colours).
Write $q(v,S)$ for the probability that the component $C_v$ of $v$ in
two independent sourceless currents meets $S$. A vertex belongs to
its component even if isolated. Then
$$
 \sum_v q(v,S)\ge \tfrac12 B\,\mathrm{cap}(S).                   \tag{3}
$$
Indeed, for nonempty $S$ normalize an optimizer $e$ by
$G(e,e)=\sum_i e_i=\mathrm{cap}(S)$. Put $Z_v=\sum_{u\in C_v}e_u$.
By switching, $\Pr(u\in C_v)=G(v,u)^2$. The two-visit identity
[Field counts (10)](../layer-comparison/field-counts.md#31-two-colours)
with both initial labels at $v$ gives
$\Pr(u,w\in C_v)\le2G(v,u)G(v,w)G(u,w)$.
Consequently
$$
 \sum_v\mathbb E Z_v=B\,\mathrm{cap}(S),\qquad
 \sum_v\mathbb E Z_v^2\le 2B\,G(e,e),
$$
using $\sum_vG(v,u)G(v,w)\le B$. Cauchy–Schwarz on sites and
currents gives (3).

Draw $x,y$ with law $U_xU_yG(x,y)/a$, then a **single** current
with sources $xy$, cancelling repeated labels. Let $T$ be the component
of $x$. The two estimates we need are
$$
 \mathbb E L(T)\ge \frac{D_4}{3sn^2},\qquad
 \mathbb E q(v,T)\le 2a,                                       \tag{4}
$$
where $D_4=-\kappa_4(\sum_i\sigma_i)/n$. These are the uniform-weight
versions of [Huang (7.10)–(7.11)](https://hexagonmath.org/pdf/2612.02399v1#page=56).

For the first estimate, take four fixed labels. If $G(1,j)=0$, read the product of this factor with a conditional expectation as the zero current mass. Equivalently one can connect components by positive bonds and take a finite-volume limit as those strengths go to zero. For a pairing
$1j\mid kl$, the mass $G(1,j)\mathbb E^{1j}G_{V\setminus T}(k,l)$
equals the single four-source mass with exactly labels $1,j$ in
the component of label one. Indeed the complement after revealing
the component carries a vacuum, which is replaced by a current
with sources $kl$. The three events are disjoint even for repeated
sites, counting labels with multiplicities. The sum of their masses
is at most the four-spin moment. Subtract from the three Wick
products and average the four labels independently with law $U$.
This yields $3a\,\mathbb E L(T)\ge D_4/n^3$.

For the second estimate, given $T$ the exterior current is a vacuum
on $H=V\setminus T$. Add an independent vacuum on $V$. For $v\notin T$
let $b$ be the conditional probability that the component of $v$
misses $T$ in this union. For vacuum pairs on $(H,H),(H,V),(V,V)$
the respective miss probabilities are $1,b,1-q(v,T)$. Each is a sum
over possible components $D\subseteq H$ containing $v$, with the same
internal two-vacuum connected weights, times respectively
$z_H(D)^2,z_H(D)z_V(D),z_V(D)^2$, where $z_W(D)$ is the ratio
of vacuum partition sums on $W\setminus D$ and $W$. All crossing
counts vanish. Cauchy–Schwarz gives $b^2\le1-q(v,T)$, so
$q(v,T)\le2(1-b)$, valid also on $T$ with $b=0$. Averaging $1-b$
gives the probability that $v$ lies in the marked component after
adding the full vacuum. Switching gives
$\sum_{x,y}U_x U_y G(x,v)G(v,y)/a=a$, proving (4).

Combining (2)–(4) gives
$$
 \frac{D_4}{3sn^2}\le a^2\mathbb E\,\mathrm{cap}(T)
      \le 4a^2s/B.
$$
For the other side use the finite-graph four-colour inequality
[Field counts (9)](../layer-comparison/field-counts.md#3-a-finite-graph-fourth-cumulant-inequality)
with the full vertex set. It gives $(ns^2)^2\le 8(n D_4/2)nB$.
This proves the two cumulant bounds of (1).

## 3. Field response at every positive field

Write $m(h)$ for the finite-volume magnetization per site. The
Lee–Yang theorem places all field zeros at $\pm i y_j$, $y_j>0$,
with multiplicity. The partition function is even and entire
of order one, so its Hadamard product divided by the value at zero
is $\prod_j(1+h^2/y_j^2)$, pairing opposite zeros. The remaining
exponential factor is constant by evenness. Hence
$$
 \frac{m(h)}{h}=\frac2n\sum_j\frac1{y_j^2+h^2},\qquad
 \frac2n\sum_j y_j^{-2}=s,\qquad
 \frac2n\sum_j y_j^{-4}=D_4/6.
$$
Thus $d(h)=1-m(h)/(sh)$ is increasing and concave as a function of
$h^2$ and vanishes at zero. Its tangent bound and §2 give
$$
 d(h)\le\min(1,h^2 D_4/(6s))\le\min(1,2h^2s^3/B).                \tag{5}
$$

To obtain the other direction, use the marked-current method of
[Li, Mei and Xia (5.8)–(5.12)](https://arxiv.org/pdf/2612.27027v2#page=23)
and the estimate just
before [Field counts (14)](../layer-comparison/field-counts.md#4-a-finite-field-inequality-with-a-cutoff-in-correlation-value)
on the same graph with marks at all sites. That argument works for any
finite graph and positive field. The random induced subgraph has
squared pair sum at most $nB$ by Griffiths, so
$$
 (h m'(h))^4\le16 h m(h) B.
$$
Integrating $(m^{3/4})'\le(3/2)B^{1/4}h^{-3/4}$ from zero gives
$$
                  m(h)^3\le1296 h B.                            \tag{6}
$$
At $h=K\sqrt{B/s^3}$ with $K^2=8\cdot1296$, (6) gives
$m(h)/(sh)\le1/2$. Concavity in $h^2$ and monotonicity now yield
$d(h)\ge\frac12\min(1,h^2s^3/(K^2B))$, as required.

For the infinite-volume estimates use cubic tori at each fixed
$\beta<\beta_c$. Subcritical exponential decay and the Simon–Lieb
cut give uniform exponential tails in periodic distance as in
[Curvature §3](../scale-control/curvature.md#3-bulk-derivatives).
Thus $s,B$ converge by uniqueness. For each pairing the switching
formula in [Field counts §3.1](../layer-comparison/field-counts.md#31-two-colours)
gives $0\le-u_4(0,a,b,c)\le 2G(0,a)G(b,c)$ with the labels permuted
accordingly. Pair zero with the furthest label to get a summable
exponential bound in the maximum of the three distances. This gives
convergence of $D_4$ too. Magnetization at every fixed positive field
converges by uniqueness. These limits prove (1) and (6) on the
lattice with $B=\mathcal B_s$. The ratio $m_\beta(h)/h$ is decreasing
by GHS and strictly decreasing by positive-field analyticity and its
zero limit at infinity. The limit at zero is $s$ by (5).

## 4. A comparison with the critical field curve

Let $m_c$ be the critical isotherm. Define $H(M)>0$ by
$m_c(H(M))/H(M)=M$ and set
$$
 Q(M)=M^3 H(M)^2,\qquad t(s)=\beta_c-b(s),\qquad A=2\sum_i J_i.
$$
The ratio defining $H$ decreases continuously and strictly from
infinity to zero by the preceding GHS and analyticity argument,
Griffiths comparison with every subcritical curve and divergence
of susceptibility. No monotonicity of $Q$ is required. For $s>1$,
$$
 \boxed{\quad
 \frac{Q(1/t(s))}{1296(1+A)}\le\mathcal B_s\le 32 Q(s/2).
 \quad}                                                         \tag{7}
$$
In fact, at $h=h_*(s)/2$ the bound (5) gives
$m_c(h)\ge m_{b(s)}(h)\ge sh/2$, so $H(s/2)\ge h_*(s)/2$.
In the other direction use the fixed-magnetization argument in
[Field counts §6.1](../layer-comparison/field-counts.md#61-fixed-magnetization)
between $b(s)$ and $\beta_c$ to obtain
$$
 m_c(h)\le m_{b(s)}(h+A t(s)m_c(h)).
$$
At $h=H(M)$ the field on the right is $(1+A M t(s))h$.
Cube and apply (6) to get
$$
 Q(M)\le1296(1+A M t(s))\mathcal B_s.                            \tag{8}
$$
Taking $M=1/t(s)$ proves (7). The same argument from
$\beta_c+t(s)$ down to $b(s)$, followed by $h\downarrow0$, gives
$m_{\beta_c+t(s)}(0+)^2\le2592 A\,t(s)\mathcal B_s$.

Write $\alpha_\pm$ for the lower and upper limits of
$\log\mathcal B_s/\log s$ as $s\to\infty$. Use $\delta_\pm$ for the
limits inferior and superior of $\log(1/h)/\log(1/m_c(h))$ at zero
and $\gamma_\pm$ for those of $\log s/\log(1/t(s))$ at infinity.
Put $d_\pm=(\delta_\pm-3)/(\delta_\pm-1)$. Then
$$
 \boxed{\qquad
 d_\pm/\gamma_+ \le \alpha_\pm \le d_\pm,\qquad
 \gamma_+\le\frac1{1-\alpha_+},\qquad
 \frac{d_+}{1+d_+}\le\alpha_+\le d_+ .
 \qquad}                                                        \tag{9}
$$
Indeed $\log Q(M)/\log M$ has limits inferior and superior $d_\pm$
by substituting $h=H(M)$. They are nonnegative by
[Field counts, Theorem 1](../layer-comparison/field-counts.md#1-statements).
Both arguments of $Q$ in (7) range continuously over all large
values. For the lower bound on $\alpha_+$ take a sequence attaining
$d_+$ at $1/t(s)$ and for the lower bound on $\alpha_-$ use the
eventual lower bound there. For the upper bounds use $s/2$.
Finally $\alpha_+\le d_+\le1/2$. Integrate the inverse
Aizenman–Graham estimate
$b'(u)\le C_J\mathcal B_u/u^2$
from [Thermal bounds §1](../critical-comparison/thermal-bounds.md#1-susceptibility)
to get $t(s)\le C_\epsilon s^{\alpha_++\epsilon-1}$ for every
sufficiently small $\epsilon>0$. This proves the middle bound of (9)
and substitution gives the last one.

In particular $\alpha_+=0$ is equivalent to $\delta_+=3$ and to
$P=2$ for the **full** critical count exponent $P$ of Field counts.
For $P>2$, (9) forces a positive upper logarithmic power of the
subcritical bubble. This rules out deriving a subpower bubble bound
in that case. The estimates use no axial counts. They do not compare
different shapes at matched susceptibility, and the two arguments
in (7) can differ by a power.

## 5. Width estimates from field measurements

With the widths of [Width bounds](../scale-control/widths.md),
for every $M\ge2$ one has
$$
 \boxed{\quad
 \frac{Q(M)}{\mathcal B_{2M}}
 \ \lesssim_J\ M W^{\rm rev}(M)
 \ \lesssim_J\ M\int_1^\infty\frac{\mathcal B_s}{M^2+s^2}\,ds
 \ \lesssim\ M\int_1^\infty\frac{Q(s/2)}{M^2+s^2}\,ds .
 \quad}                                                         \tag{10}
$$
The leftmost ratio is at least $1/32$ by (7). Indeed
$W(M)\ge(4/5)t(2M)$ since $s^2/(M^2+s^2)\ge4/5$ above level $2M$.
Apply (8) at $s=2M$ and use $MW(M)\gtrsim_J1$ and
$W(M)\asymp_J W^{\rm rev}(M)$ from
[Domination §4](../thermal-weight/domination.md). The next inequality
uses $s^2b'(s)\lesssim_J\mathcal B_s$ in the level integral for $W$.
On compact level intervals the bound follows from the positive
nearest-neighbour variance contribution to the susceptibility
derivative. The last estimate is (7). By (1) one can substitute
$s^3 h_*(s)^2$ or $s^4/D_{4,s}$ for $\mathcal B_s$ throughout (10)
up to absolute factors. In particular, if the ratio $H(M)/h_*(2M)$
diverges, the reverse width exceeds the scale $1/M$ by a factor
that tends to infinity.

## 6. Deterministic regression

Run [check_field.py](check_field.py) using Python 3.10 or later. The
script computes rational spin sums for a single spin, a triangular prism
and a cube, with unequal couplings by orientation on the last two.
It recovers single-source-pair and double-vacuum component weights by
splitting off the connected part in induced subgraphs. It checks
(2)–(4) using all deletion sets, the cumulant bounds, and field
inequalities at seven fields using rational bounds for logarithms.
It also tests the finite analogue of (8) at two inverse temperatures.
The checks test normalizations and constants on these examples. They
do not test the infinite-volume limits or establish a width comparison
between different shapes.
