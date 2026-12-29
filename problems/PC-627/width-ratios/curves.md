# A lower curvature bound and absolute variation of the thermal law

Consider the zero-field nearest-neighbour Ising model on the simple cubic
lattice with weight proportional to $\exp(\sum_{xy}K_{xy}\sigma_x\sigma_y)$,
one term per undirected bond, $\sigma_x=\pm1$. Set $K_{xy}=K_j>0$ on
axis $j$ and let $\partial_j$ vary that entire orientation. In the
disordered region write
$$
 s=\chi,\qquad s_i=\partial_i\chi,\qquad s_{ij}=\partial_j\partial_i\chi,
 \qquad A_i=\frac{s_i}{2s^2}.
$$
Then $0<A_i\le1$. With $c_j$ as in [Curvature](../scale-control/curvature.md),
$$
 \boxed{\quad
 \frac{s_i s_j}{s}-2s^2\sqrt{A_i(1-A_i)(2s/K_j+12s^2)}
 \ \le\ s_{ij}\ \le\ 4s\min(c_js_i,c_is_j).
 \quad}                                                        \tag{1}
$$
The upper bound is from that note. The lower bound uses the variance
of a log probability derivative for **one** source component, even though
$A_i$ involves two sources. The lower bounds with $i,j$ interchanged
also apply. Sections 3 and 4 give consequences at matched susceptibility,
including a separate integral bound that needs only the upper half of (1).

## 1. Variance under a single random sink

Work first on a finite cubic torus $V$ of side at least three. Write
$G_U(x,y)$ for the spin correlation on the induced graph $U\subset V$,
extended by zero off $U$, and $s_U(x)=\sum_y G_U(x,y)$. Thus $s_V(x)=s$.
Write $Z_U$ for the sourceless current partition function. At root $b$,
take a sink $z$ with law $G_V(b,z)/s$, and two independent currents
with sources $b,z$ and $\varnothing$ respectively. Record the component
$C$ of $b$ in their sum, the internal currents in it and the sink. Put
$H=V\setminus C$ and define
$$
 \Gamma_C(x,y)=G_V(x,y)-G_H(x,y),\qquad
 \Delta_j(C)=\sum_{f\parallel j}\Gamma_C(f),\qquad
 N_j(C)=\sum_{f\parallel j,\ f\subset C}(n_1(f)+n_2(f)).
$$
Here $G_U(f)$ uses the endpoints of $f$. Denote the law of the record
by $\mu_b$. Its probability at any admissible record equals the product
of the two internal current weights times $Z_H^2/(Z_V^2s)$. All crossing
counts vanish. Its logarithmic derivative is therefore
$$
 L_j=\frac{N_j(C)}{K_j}-2\Delta_j(C)-\partial_j\log s.
$$
In derivatives of a function of the record, hold the record fixed.
Differentiating normalization twice gives
$$
 \mathbb E L_j=0,\qquad
 \mathbb E L_j^2=-\mathbb E\partial_jL_j
 =\frac{2s}{K_j}+2\mathbb E\partial_j\Delta_j(C)+\partial_j^2\log s. \tag{2}
$$
Indeed $\mathbb E N_j(C)/K_j=2s$ by summing
[Curvature (3)](../scale-control/curvature.md). Factorial tails justify
the derivatives on every compact positive coupling box for this finite graph.

For arbitrary vertices $u,v$,
$$
 0\le\mathbb E\Gamma_C(u,v)
 \le \tfrac12[G_V(b,u)+G_V(b,v)].                               \tag{3}
$$
For distinct vertices the fixed-sink connected weight in
[Curvature §1](../scale-control/curvature.md) gives
$$
 2s\mathbb E\Gamma_C(u,v)
 =s[G_V(b,u)+G_V(b,v)]
   -\sum_z\operatorname{Cov}_V(\sigma_b\sigma_z,\sigma_u\sigma_v).
$$
That switching argument uses only the marked vertices, so adjacency
is unnecessary. The covariance sum is nonnegative by GKS. For $u=v$
the left side of (3) is $\Pr(u\in C)=G_V(b,u)$.

To bound $\partial_j\Delta_j$ define
$$
 P_U(xy,pq)=G_U(x,p)G_U(y,q)+G_U(x,q)G_U(y,p).
$$
For $f=xy,g=pq$ parallel to $j$ the contribution of $g$ to the
derivative of $\Gamma_C(f)$ is at most $P_V(f,g)-P_H(f,g)$.
Indeed a bond covariance equals $P$ plus the fourth spin cumulant.
When all four marks lie in $H$, the fourth cumulant in $V$ is no
larger than the one in $H$, by monotonicity of the negative fourth
cumulant ([Camia, Jiang and Newman](https://arxiv.org/abs/2207.12247),
[corrected proof](https://arxiv.org/abs/2611.09151)). Isolate the
deleted vertices first, then restore their bonds. If any mark is
outside $H$, both the induced derivative contribution and $P_H$ vanish
and the claim follows from the nonpositive fourth cumulant in $V$.
Repeated marks are allowed. For example with $x=p$ the cumulant
is $-2G(x,y)G(x,q)$, which also gives the required monotonicity.

Bound each product difference by the sum with one factor replaced by
$\Gamma_C$ and the other kept at its full value. Orient $f,g$ in
the positive direction $e_j$. After using (3), each of the four
resulting sums costs at most $s^2$. For example
$$
 \sum_{x,p}\mathbb E\Gamma_C(x,p)G_V(x+e_j,p+e_j)
 \le \tfrac12\sum_{x,p}[G_V(b,x)+G_V(b,p)]G_V(x+e_j,p+e_j)=s^2 .
$$
Consequently $\mathbb E\partial_j\Delta_j(C)\le4s^2$. Also
$\partial_j^2\log s\le 4s(s_j/s)-(s_j/s)^2\le4s^2$ by the upper
half of (1). Thus
$$
 \boxed{\quad\mathbb E L_j^2\le 2s/K_j+12s^2.\quad}              \tag{4}
$$
This argument keeps the copies and the loss together. It does not
require a second-moment estimate for either one separately.

## 2. Reweighting and the bulk limit

For a second root $a\ne b$, let $S=\sum_{x\in V}\sigma_x$,
$R_{ab}=\operatorname{Cov}(\sigma_a\sigma_b,S^2)$ and
$Y=s_H(a)/s\in[0,1]$. The two-source factorization of
[Curvature §2](../scale-control/curvature.md) gives
$$
 R_{ab}=2s\,\mathbb E_{\mu_b}s_H(a),\qquad
 A_{ab}:=\frac{R_{ab}}{2s^2}=\mathbb E_{\mu_b}Y .
$$
In fact, in the two independent random-sink currents restricted to
disconnection, the outside factor for the record at $b$ is
$Z_H^2s_H(a)$ instead of $Z_H^2$. This includes zero when $a\in C$.
Differentiating the first identity, GKS makes the derivatives of the
prefactor and of $s_H(a)$ nonnegative. Hence
$$
 \partial_j R_{ab}-\frac{s_j}{s}R_{ab}
 \ge 2s^2\mathbb E[(Y-A_{ab})L_j]
 \ge -2s^2\sqrt{A_{ab}(1-A_{ab})\mathbb E L_j^2}.
$$
For $a=0,b=e_i$, translation invariance gives $R_{ab}=s_i$.
This proves (1) on the torus. To pass to infinite volume, integrate
the lower bound on a short segment varying $K_j$ inside a positive
subcritical box. The torus row sums and first derivatives converge
there with a common majorant by [Curvature §3](../scale-control/curvature.md).
The right side is continuous in these quantities with $K_j$ bounded
away from zero. Bounded convergence followed by differentiation gives
the claim, using the continuous second derivatives established in
[Normals §2](../critical-comparison/normals.md).

## 3. Pointwise and integral bounds on a matched level

Put $J(x)=(e^{x_1},e^{x_2},1)$, $K=b_x(s)J(x)$, where
$\chi(b_x(s)J(x))=s$, and write
$$
 r_x(s)=\sum_i J_i s_i,\quad b'_x(s)=1/r_x(s),\quad
 F_s(x)=-\log b_x(s),\quad
 \mathcal A_x(s)=r_x(s)/(2s^2).
$$
A prime now denotes the derivative in $s$. All $x$ derivatives below
hold $s$ fixed. Constants are uniform on a fixed compact shape square.
For $s\ge2$ the couplings stay bounded above and away from zero.
The Aizenman–Graham estimate and the three-dimensional bubble bound
give $c s^{3/2}\le r_x(s)\le C s^2$, as in
[Thermal bounds §1](../critical-comparison/thermal-bounds.md)
and [Thermal §2](../fixed-ratios/thermal.md). Their constants can
be taken uniform here since the couplings stay in a compact positive
box and the nearest-neighbour Fourier symbols have a common quadratic
lower bound. The gradient of $F_s$ consists of the first two entries
of $(J_i s_i/r_x)_i$, so it and the first shape derivatives of $K$
are bounded. Differentiating once more gives, with $r=r_x(s)$,
$$
 B_x(s):=\|D_x^2 F_s\|+\|\nabla_x\log\mathcal A_x(s)\|
 \le C\left(1+\sum_{i,j}|s_{ij}|/r\right).
$$
Indeed the second derivatives of $K$ contribute bounded terms and
the coefficient $-b_x(s)r$ on the Hessian of $F_s$. Since
$A_i\le C r/s^2$, (1) gives
$$
 B_x(s)\le C s^2/\sqrt r\le C s^{5/4}.                          \tag{5}
$$
This improves the $O(s^9)$ estimate on the level graph in
[Normals (3)](../critical-comparison/normals.md).

There is a sharper bound **in the original thermal measure**. Only
the upper half of (1) is needed for it. Indeed
$r'(s)=\sum_{ij}J_iJ_j s_{ij}/r$ and the weighted sum of the positive
parts of $s_{ij}$ is at most $Csr$. Thus
$$
 B_x(s)\le C_1s-C_2 r'(s)
$$
for a fixed $C_2>0$ and sufficiently large $C_1$.
Integrating against $ds/r$ on
$[L,2L]$ gives an upper bound
$$
 2C_1L\int_L^{2L} b'_x(s)\,ds+C_2\log[r(L)/r(2L)] .
$$
For $2L\le v\le4L$, $r'(v)\le C v$ implies
$r(v)\le r(2L)+C' L(v-2L)$. Hence
$$
 L\int_{2L}^{4L}\frac{dv}{r(v)}
 \ge \frac1{C'}\log\!\left(1+\frac{2C'L^2}{r(2L)}\right).
$$
Increase $C'$ so that $r(L)\le 2C'L^2$. This absorbs the endpoint
term and proves
$$
 \boxed{\quad
 \int_L^{2L} B_x(s)b'_x(s)\,ds
 \le C L \int_L^{4L} b'_x(s)\,ds \qquad (L\ge2).
 \quad}                                                        \tag{6}
$$
For $1<s\le2$ the same $B_x$ is uniformly bounded. Near $s=1$,
$\chi(\beta J)-1=2\beta\sum_i J_i+O(\beta^2)$ with smooth dependence
on the shape by the high-temperature expansion. Apply the implicit
function theorem and factor $s-1$ out of $b_x(s)$ before taking
its logarithm.
Away from $s=1$ compactness suffices.

Set $f_M(s)=s^2/(M^2+s^2)$, $W_x=\int_1^\infty f_M b'_x\,ds$,
$d\pi_x=f_M b'_x\,ds/W_x$. On $[L,4L]$ the increasing function $f_M$
changes by at most a factor $16$. Summing (6) over dyadic bands,
with bounded overlap on the right, gives
$$
 \boxed{\quad \int_1^\infty \frac{B_x(s)}s\,d\pi_x(s)\le C.\quad} \tag{7}
$$
In particular on $[aM,bM]$ with fixed $0<a<b$ the original thermal
mass of $B_x(s)>M^{1+\epsilon}$ is $O_b(M^{-\epsilon})$.
This concerns fluctuations of shape derivatives, and does not bound
the mass of every short set of levels.

## 4. Moving the coupling ratios

For two shapes $x,y$ in the square let $\delta=|x-y|\le1/4$.
The inverse slopes obey the unweighted absolute estimate
$$
 \int_1^\infty |b'_x(s)-b'_y(s)|\,ds\le C\sqrt\delta.             \tag{8}
$$
Indeed $\|\nabla_x b'_x\|\le b'_x B_x$, and (6) bounds the integral
of this gradient on $[L,2L]$ by $C\sqrt L$ since $b'_x\le C s^{-3/2}$.
Integrate along the segment from $x$ to $y$, summing dyadic bands up to
$1/\delta$, for cost $O(\sqrt\delta)$. The remaining tails cost the
same by integrating $Cs^{-3/2}$ directly. The case $\delta=0$ is immediate.
Consequently the total variation norm $\int|d\pi_x-d\pi_y|$ is at most
$C\sqrt\delta/\max(W_x,W_y)$ by subtracting the unnormalized measures
before correcting their masses.

There is also a weighted estimate valid at larger displacements,
$$
 \int_1^\infty \min(1,M/s)|d\pi_x-d\pi_y|
 \le C\min(1,M\delta),\qquad M\ge2.                              \tag{9}
$$
In fact monotonicity under componentwise increases and homogeneity
give $e^{-\delta}b_x(s)\le b_y(s)\le e^\delta b_x(s)$, also at
$s=\infty$. Integration by parts in $W$ thus gives
$|W_x-W_y|\le C\delta$. Since $W_x\ge c/M$ by $r_x(s)\le Cs^2$,
the mass correction in a normalized derivative costs at most $CM$.
For the derivative of $b'_x$ the weighted integral after normalization
is at most $M\int B_x(s)\,d\pi_x/s\le CM$ by (7). Integrate on
the shape segment, using absolute continuity of $W$ there, and also
use the trivial bound two. This establishes (9) for every measurable
set of levels, including sets varying with $M$.

In particular these estimates do not require an axial count exponent.
The bound $|W_x-W_y|\le C\delta$ alone already implies a log-width
difference $o(\log M)$ for moving shapes with
$\log(1+M\delta)=o(\log M)$, also for the reverse widths by
[Domination §4](../thermal-weight/domination.md). The new bounds
control absolute variation within the level distribution. For two
distinct **fixed** shapes (9) saturates and (7) still allows a
derivative of order $M$ on the central band. They leave open the
fixed-shape signed average in
[Comparison (1)](../thermal-weight/comparison.md).

## Finite check

Run [check_curves.py](check_curves.py) with Python 3.10 or later.
It enumerates spins on all 512 induced subgraphs of a $3\times3$
torus at three anisotropic coupling pairs, including cases of both
signs of the second derivative. The finite argument in §§1–2 works
in two or three dimensions. The test does not concern the
infinite-volume argument or the estimates in §§3–4.

For each induced graph $D$ containing $b$, extract the connected
weight $m_D$ by solving in increasing order of size
$$
 Z_D^2s_D(b)=\sum_{b\in C\subseteq D}m_C Z_{D\setminus C}^2 .
$$
The same recursion differentiated twice gives the sums weighted
by $N_j/K_j$ and $N_j(N_j-1)/K_j^2$ within each component.
This retains the internal count variance. It sums all current
multiplicities through spin identities. At $e^{K_j}=p/q$ rational,
the check of (2) cancels $2s/K_j$ on both sides, so only rational
arithmetic remains. For the numerical instances of Cauchy–Schwarz
and the lower inequality in (1) the program verifies a stronger
rational test using $1/K_j\ge q/(p-q)$.
