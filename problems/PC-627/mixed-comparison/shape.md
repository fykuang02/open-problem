# Even cumulant contractions and two-sided control at matched levels

Consider the zero-field cubic Ising model with positive couplings $K_i$
on the three orientations, spins $\pm1$, and one log-weight term per
undirected bond. In the disordered phase write
$$
 s=\chi,\qquad s_i=\partial_i s,\qquad A_i=s_i/(2s^2),\qquad
 L_i=1+\log(1/A_i).
$$
Here $\partial_i$ varies all the couplings on orientation $i$ together.
On every positive compact coupling box, throughout its subcritical part,
$$
 \boxed{\qquad -C s L_i^{3/2}\ \le\ \partial_j\log s_i\ \le\ 4s .\qquad}
 \tag{1}
$$
The upper bound follows from [Curvature (1)](../scale-control/curvature.md).
The new lower bound replaces a loss of order $A_i^{-1/2}$ in
[Curves (1)](../width-ratios/curves.md) by a power of its logarithm.
It comes from an all-orders estimate for the changes in correlations
when a random-current component is removed. We give the finite-graph
estimate first.

For the thermal comparison, (1) implies that a power discrepancy of
**any** size $\lambda>0$ forces separation over two independently
variable, two-sided intervals of power size in $\sqrt{s}$. The intervals
can be enlarged further according to the response at the sampled
level. The conclusion also allows perturbations of both shapes.
See §5. These are consequences of a hypothetical discrepancy.
The exclusion of that discrepancy remains open.

## 1. A connected pairing bound

Work on any finite graph with zero field and nonnegative pair couplings.
Labels are distinct as indices and can name the same vertex. For a list
$B$ of $2m$ labels let $U(B)$ be the spin cumulant multiplied by
$(-1)^{m-1}$. Write $G(x,y)$ for the two-point function.
We use nonnegativity and coupling monotonicity of $U$ at every order,
including repeated sites, by [Camia, Jiang and Newman, Theorem 1](https://arxiv.org/pdf/2611.09151#page=1)
in the correction to [their original paper](https://arxiv.org/abs/2207.12247).

For $m\ge2$ choose **any** two distinct labels $p,q$ of $B$. Then
$$
 U(B)\le
 \sum_{\substack{D\subset B\setminus\{p,q\}\\|D|\ {\rm odd}}}
 U(\{p\}\cup D)\,U(B\setminus(\{p\}\cup D)).
 \tag{2}
$$
Indeed differentiate the generating function $\log Z(h)$ first in
the coupling of the two named sites. The result is
$\partial_{h_p}\partial_{h_q}\log Z+
(\partial_{h_p}\log Z)(\partial_{h_q}\log Z)$.
Differentiate with respect to all remaining fields and set $h=0$.
With the sign for $U(B\setminus\{p,q\})$, the resulting derivative is
the right side of (2) minus $U(B)$. The coupling can be added with
initial value zero. When the two sites coincide the differentiated
interaction is the constant one and (2) is equality.

Fix an arbitrary perfect matching $E$ of the $2m$ labels. There is a
list of at most $(2m-1)!$ matchings $P$, allowing repetitions, with
$$
 U(B)\le\sum_{P}\prod_{\{x,y\}\in P}G(x,y),
 \qquad E\cup P\ \text{a single alternating cycle for each term}.
 \tag{3}
$$
Use a multigraph, so a doubled edge is a cycle for $m=1$. The list
depends on the labels and $E$ alone, independently of the assigned
sites and couplings.

To prove (3), regard the current factors $U$ of one term as vertices,
each with its labels as incident half-edges. Join paired half-edges
according to $E$. The initial graph consists of one vertex and loops.
Maintain connectivity and even degrees throughout. At a vertex of
degree at least four choose a cycle through it, possibly a loop or a
pair of parallel edges. Such a cycle exists since a connected graph of
even degrees has no bridge. Use the two half-edges of that cycle there
as $p,q$ in (2). In every new term these labels are at different
vertices. The remainder of the cycle still connects them, so the split
preserves connectivity. Both degrees are positive and even. Repeat
until every degree is two, using a fixed rule on the abstract labels
for all choices. The resulting pairs give (3).

For the count, the number of leaves arising from a block of size $2m$
is bounded by $N_m$, where $N_1=1$ and
$$
 N_m=\sum_{r=1}^{m-1}\binom{2m-2}{2r-1} N_r N_{m-r}.
$$
For example one can finish the first child before starting the second,
always retaining the current graph of all factors. The bound is uniform
in that graph. Induction gives $N_m\le(m-1)(2m-2)!\le(2m-1)!$ for
$m\ge2$.

## 2. Moments of the correlation loss

Use the single-root law of [Curvature §1](../scale-control/curvature.md).
On the finite graph $V$ put $s_V(b)=\sum_z G_V(b,z)$ and
$S=\max_b s_V(b)$. At $b$ draw a sink $z$ with probability
$G_V(b,z)/s_V(b)$, take independent currents with sources $bz$ and
$\varnothing$, and call the component of $b$ in their sum $C$.
Denote this law by $\mu_b$. Extend $G_H$ on $H=V\setminus C$ by zero
on every pair with at least one deleted endpoint.
For any nonnegative matrix $Q$ with row and column sums at most one put
$$
 \Gamma_C(x,y)=G_V(x,y)-G_H(x,y),\qquad
 \Delta_Q(C)=\sum_{x,y}Q(x,y)\Gamma_C(x,y).
$$
Then for every integer $k\ge1$,
$$
 \boxed{\qquad
 2^k\mathbb E_{\mu_b}\Delta_Q(C)^k\ \le\ (2k+1)!\,S^k .
 \qquad} \tag{4}
$$
This includes an orientation sum by taking $Q(x,y)=\mathbf1_{y=x+e_j}$
on a torus. Another choice, with shifted copies of $G_V/S$, will
control a second derivative.

For a graph $D$ use the Taylor expansion at zero of
$F_D(h)=-\log\langle\exp(i\sum_{x\in D} h_x\sigma_x)\rangle_{D,0}$.
Its even derivatives at zero are $U_D$ and the odd ones vanish.
By [Camia, Jiang and Newman, Lemma 1, (6) and (8)–(9)](https://arxiv.org/pdf/2611.09151#page=2),
$$
 \sum_z \partial_{h_b}\partial_{h_z} F_V(h)
   =s_V(b)\,\mathbb E_{\mu_b}
         \exp\big(2[F_V(h)-F_H(h)]\big).
 \tag{5}
$$
Indeed at fixed $z$ the weight of $C$ in that formula is
$G_V(b,z)$ times its probability under the two currents.
For a connected internal total of $l$ labelled copies the number of
colourings with those sources is $2^{l-|C|+1}$, and the exterior has
two vacuum factors. With spin partition functions normalized by
$2^{-|V|}$ this gives the same weights as (9) there. This also covers
$z=b$. See [Response §1](../width-ratios/response.md) for the
uniform real-field version.

All derivatives at zero of $F_V-F_H$ are nonnegative by the theorem
used in §1, on isolating the deleted vertices and restoring their
bonds. Its second derivative matrix there is $\Gamma_C$.
Differentiate (5) with $k$ prescribed pairs of field labels
$(x_l,y_l)$. In the exponential retain only the partition of the
derivatives into those very pairs. This gives
$$
 2^k s_V(b)\,\mathbb E_{\mu_b}\prod_{l=1}^k\Gamma_C(x_l,y_l)
 \le\sum_z U_V(b,z,x_1,y_1,\ldots,x_k,y_k).
 \tag{6}
$$
Repeated vertex names still correspond to separately labelled
derivatives.

Multiply by $\prod_l Q(x_l,y_l)$ and sum the sites. For (3) take
$E$ to consist of $(b,z)$ and the $k$ prescribed pairs. Removing
the edge $(b,z)$ of the alternating cycle leaves a path starting at
$b$ and ending at $z$. It alternates $k+1$ factors $G_V$ with $k$
matrices $Q$ or $Q^T$. The sum is at most $s_V(b) S^k$ by the row
sums, retaining the exact first row. Summation over the list in (3)
and division by $s_V(b)$ prove (4).

## 3. Two source components and a lower bound on the second log derivative

Work on a cubic torus of side at least three with positive couplings
constant by orientation. Its common row sum is $s$. At distinct roots
$a,b$ use the two random sinks and two currents of
[Curvature §2](../scale-control/curvature.md). Put
$$
 R=\operatorname{Cov}\!\left(\sigma_a\sigma_b,
              \left(\sum_{x\in V}\sigma_x\right)^2\right),\qquad
 A=R/(2s^2),\qquad L=1+\log(1/A).
$$
Here $0<A\le1$ is the probability of disconnection of the roots.
Under the law conditional on disconnection write $\mathbb E_D$ for
expectation, $C_b,C_a$ for their components and $H_b=V\setminus C_b$,
$H=H_b\setminus C_a$. We claim
$$
 \mathbb E_D\sum_{x,y}Q(x,y)[G_V(x,y)-G_H(x,y)]\le C s L^2
 \tag{7}
$$
for every matrix allowed in (4), with an absolute constant.

Indeed the law of the record at $b$ has density
$s_{H_b}(a)/(s A)$ relative to $\mu_b$, taking zero for a deleted
$a$. Given this record the component at $a$ has the single-root law
on $H_b$. Both facts follow by factoring the exterior currents as in
[Curves §2](../width-ratios/curves.md).
For the loss from $V$ to $H_b$ take $k=\lceil L\rceil$ in (4).
The $k$-th moment under the conditional law is at most $1/A$ times
its original value. Taking the $k$-th root costs $A^{-1/k}\le e$ and
$((2k+1)!)^{1/k}\le C k^2$. For the loss from $H_b$ to $H$ use (4)
at $k=1$ with the restricted $Q$ and $S\le s$ by Griffiths.
Adding the two losses proves (7).

Let $N_j$ count the copies parallel to $j$ in the two marked
components and put
$\Delta_j=\sum_{x}[G_V(x,x+e_j)-G_H(x,x+e_j)]$.
Differentiating at a fixed record retains the exterior normalization
$Z_H^2/Z_V^2$. The unnormalized total mass of the records after this
division is $R/2$. Consequently
$$
 \begin{aligned}
 \partial_j\log R&=\mathbb E_D[N_j/K_j-2\Delta_j],\\
 \partial_j^2\log R&=
    \operatorname{Var}_D(N_j/K_j-2\Delta_j)
    -\mathbb E_D[N_j/K_j^2+2\partial_j\Delta_j].
 \end{aligned} \tag{8}
$$
Here the derivative in the last expectation holds $H$ fixed.
All count derivatives are allowed by factorial tails on a finite
graph. By [Curvature (3)–(4)](../scale-control/curvature.md),
$\mathbb E_D N_j/K_j\le4s$. In fact conditional on the other
component, in the remaining graph $U$ a root $o$ contributes
$$
 \sum_{xy\parallel j,\ xy\subset U}
 \frac{G_U(o,x)s_U(y)+G_U(o,y)s_U(x)}{s_U(o)}\le2s.
$$
Use this separately for each of the two roots.

For the last derivative in (8) use the fourth-cumulant argument in
[Curves §1](../width-ratios/curves.md). The contribution of bonds
$xy,pq$ to the derivative of the loss is at most the difference
between $G(x,p)G(y,q)+G(x,q)G(y,p)$ in $V$ and in $H$.
Indeed the remaining term is a difference of fourth cumulants,
nonpositive by coupling monotonicity, also if a mark is deleted.
Write $\Gamma=G_V-G_H$ here. The product differences are bounded by
$$
 \Gamma(x,p)G_V(y,q)+\Gamma(y,q)G_V(x,p)
 +\Gamma(x,q)G_V(y,p)+\Gamma(y,p)G_V(x,q).
$$
Set $y=x+e_j,\ q=p+e_j$ and sum over $x,p$. Each of the four terms
uses (7) with a matrix obtained from $G_V/s$ by translating rows and
columns. Therefore
$$
 \partial_j^2\log R\ge -4s/K_j-C s^2 L^2,\qquad
 \partial_j\log R\le4s .
 \tag{9}
$$
The factor $s^2 L^2$ controls only the expected change in the energy
variance due to deleting the two components. There is no volume
factor from the full partition function.

## 4. A short backward step and shape derivatives

Suppose $K_j\ge k_0>0$. Take
$h=c_0/(s\sqrt L)$ with $c_0=\min(1,k_0/2)$.
Along $K-u e_j$, $0\le u\le h$, the new susceptibility is at most
$s$. By the upper derivative bound of (9),
$\log R(K-u e_j)\ge\log R(K)-4su$. Hence the new $L$ is at most
$L+4sh\le5L$. Taylor's inequality using (9) now gives
$$
 L-1\ \ge\ \log R(K-h e_j)-\log R(K)
 \ \ge\ -h\,\partial_j\log R(K)-C_{k_0} h^2s^2 L^2 .
$$
The first inequality uses $R(K-h e_j)\le 2s^2$.
Division by $h$ proves (1) on the torus since at $a=0,b=e_i$
one has $s_i=R$ by translation invariance.

For the lattice integrate the two inequalities of (1) on any short
segment in direction $j$ inside a positive subcritical box. On this
segment the torus row sums and $s_i$ converge with a common majorant
by [Curvature §3](../scale-control/curvature.md), using the
Simon–Lieb cut at the upper corner and the two-product bound for
the bond covariance. The contribution of the bond variance gives
a uniform positive lower bound on $s_i$ by finite energy. Pass to
the limit by bounded convergence and differentiate as in that note,
using [Normals §2](../critical-comparison/normals.md).

At matched level $s$ let $J(x)=(e^{x_1},e^{x_2},1)$,
$K=b_x(s)J(x)$ with $\chi(K)=s$, $F_s(x)=-\log b_x(s)$ and
$\mathcal A_x(s)=\sum_i J_i(x)A_i(K)$. Uniformly on a compact
shape square for $s\ge2$ we get
$$
 \boxed{\qquad \|D_x^2 F_s\|+
       \|\nabla_x\log\mathcal A_x(s)\|
      \le C s (1+\log s)^{3/2}. \qquad} \tag{10}
$$
In fact the first shape derivatives of $K$ are bounded since
$\partial_{x_i}F_s=J_i s_i/\sum_j J_j s_j$ for $i=1,2$.
The couplings remain in a compact positive box. By
[Curves §3](../width-ratios/curves.md), $r=\sum_i J_i s_i\ge c s^{3/2}$
uniformly. The bound
$\sum_i s_i L_i^{3/2}\le C r(1+\log s)^{3/2}$ follows by separating
the indices with $A_i\ge s^{-1}$, and using
$u(1+\log(1/u))^{3/2}\le C\sqrt u$ for the others.
Apply (1) to the derivatives of $s_i$ in the displayed gradient
formula and in $\mathcal A_x=r/(2s^2)$. This proves (10).

## 5. Separation on intervals scaled by the observed response

At fixed shape $J$ use the notation of [Windows](../width-ratios/windows.md)
$$
 H_J(s)=1/\mathcal A_J(s),\qquad
 g_J(t)=t\mathcal A_J(t^2),\qquad
 d\pi_{J,M}(s)=\frac{H_J(s)\,ds}{2 W_J(M)(M^2+s^2)} .
$$
Here $W_J(M)$ normalizes the probability measure, and $W_J^{\rm rev}$
uses the reciprocal reverse return in place of $H_J$ in that
normalization. The constants below may depend on the fixed shapes.
For $t\ge1$ we have
$$
 c_J\le g_J(t)\le C_J t,\qquad
 -C_J(1+\log t)^{3/2}\le g'_J(t)\le C_J .
 \tag{11}
$$
Indeed the value and upper derivative bounds are [Windows (1)–(2)](../width-ratios/windows.md).
Along the ray $K=\beta J$, (1) and the weighted estimate in the proof
of (10) give $|\chi''|/\chi'\le C_J s(1+\log s)^{3/2}$ for $s\ge2$.
Now $g'_J(t)=\chi''/(s\chi')-3\mathcal A_J(s)$ at $s=t^2$.
Bounded initial levels follow by smoothness including at $\beta=0$.

Suppose that along a sequence $M\to\infty$ the reverse widths satisfy
$W_A^{\rm rev}/W_B^{\rm rev}\ge M^\lambda$ for two fixed shapes
and some $\lambda>0$. Necessarily $\lambda\le1/2$ by
[Windows (1)](../width-ratios/windows.md). Choose
$$
 \rho>0,\quad \alpha,\nu\ge0,\qquad
 \kappa=\max(\rho+\alpha,\nu)<\lambda.
$$
For $s=t^2$ drawn from the **original** law $\pi_{A,M}$, except on
a set of probability $O(M^{\kappa-\lambda}(1+\log M)^2)$,
$$
 \boxed{\quad
 H_A((t+u)^2)> M^\rho H_B((t+v)^2)
 \quad\text{for all}\quad
 |u|\le M^\alpha g_A(t),\quad |v|\le M^\nu g_A(t).
 \quad} \tag{12}
$$
The comparison continues to hold with the two shapes independently
moved in log ratios by at most $1/[t^2(1+\log t)^{3/2}]$, using the
same intervals and the original sampling law. Fix the overall scale
$J_3$ of each shape during this movement.

In fact $\mathbb E_{\pi_{A,M}}[g_A(t)/g_B(t)]=W_B/W_A\le C M^{-\lambda}$
by [Domination §4](../thermal-weight/domination.md).
The probability of $t>M^2$ is $O(M^{-1})$ by $g_A\ge c_A$ and
$W_A\ge c_A/M$. Outside this tail and the exceptional set from
Markov's inequality we have
$$
 g_B(t)> M^\kappa (1+\log M)^2 g_A(t).
$$
In particular $t$ is large and all offsets in (12) are $o(t)$ since
$g_B(t)\le C_B t$. By (11) throughout those intervals,
$$
 g_B(t+v)\ge g_B(t)/2,\qquad
 g_A(t+u)\le C M^\alpha (1+\log M)^{3/2}g_A(t).
$$
The resulting lower bound for the ratio of the two $H$ values exceeds
$c M^\rho(1+\log M)^{1/2}$. Formula (10) allows the indicated shape
changes with a bounded factor loss. This proves (12), including the
perturbed version. Since $g_A\ge c_A$, one can also take unscaled
intervals of lengths $2M^\alpha$ and $2M^\nu$ by increasing the
exponents slightly within their strict constraints.

This removes the $\lambda>1/4$ requirement for a power-size backward
interval in [Back (2)](../width-ratios/back.md). It does not bound
the ratio of the two widths for fixed distinct shapes. In particular
the scalar profiles of [Threshold](../width-ratios/threshold.md)
are compatible with (11) and can have unequal width powers. The
derivative estimate (10) still grows with $s$, so integrating it over
a fixed shape segment would not give the desired sublogarithmic error.

## 6. Finite checks

[check_shape.py](check_shape.py) constructs the pairing lists in (3)
for $1\le m\le5$ and checks that every leaf gives one cycle. For a
four-site ring and a star with unequal couplings it enumerates all
spins on every induced graph and recovers the component weights by
subtracting proper components. The derivatives of (5) are compared
with direct spin cumulants at orders four, six and eight using
$Q(x,y)=\mathbf1_{y=x+1\bmod 4}$. It checks both sides of (6), the
moment bound, and the two derivatives of (8) with all interactions
varied by a common additive shift. In the second derivative the
$N_j/K_j^2$ correction cancels the difference between ordinary and
factorial count moments, allowing rational arithmetic. For unequal
couplings this cancellation is applied edge by edge. The finite checks
do not verify the bulk limit or the width comparison.
