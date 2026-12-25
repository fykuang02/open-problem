# Critical temperature and directional response in the anisotropic Ising model

This note concerns [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/). It gives a joint constraint on the directional responses of three types of observables, and a sufficient condition for equality of powers at two fixed ratios. The condition remains unproved. No numerical critical point or exponent enters.

## 1. Thresholds and temperature

Use the zero-field nearest-neighbour ferromagnet on $\mathbb Z^3$ with one term $K_i\sigma_v\sigma_{v+e_i}$ per bond parallel to axis $i$, where $K=\beta J$ and $J_i>0$. Write

$$
 J(s)=(e^{s_1},e^{s_2},1),\qquad T(s)=-\log\beta_c(J(s)).
$$

For real $u>0$, let $T^Q_u(s)$ be minus the log of the infimum of $\beta>0$ satisfying the test in the table. Extend the two disordered observables by $+\infty$ for $\beta\ge\beta_c$.

| Observable $Q$ | Test at $\beta J(s)$ | Side of $T$ |
|---|---|---|
| Plus magnetization $m$ | $m\ge e^{-u}$ | $T^m_u<T$ |
| Free susceptibility $\chi=\sum_zG(z)$ | $\chi\ge e^u$ | $T^\chi_u>T$ |
| Exponential length $\xi_b$, $b\in\mathbb Z^3\setminus\{0\}$ | $\xi_b\ge e^u$ | $T^{\xi_b}_u>T$ |

Here $G(z)=\langle\sigma_0\sigma_z\rangle$ and $1/\xi_b=\lim_n -n^{-1}\log G(nb)$. Section 5 verifies the endpoint facts. In particular, the tests give finite Lipschitz graphs, and

$$
 T^Q_u\longrightarrow T\quad\text{locally uniformly},\qquad
 0<T-T^m_u\le-\tfrac12\log(1-e^{-2u}).                     \tag{1}
$$

Indeed, each graph extends to all three log couplings as
$f(x)=x_3+f(x_1-x_3,x_2-x_3)$, using the same letter for its restriction. Each extension is coordinatewise nondecreasing by Griffiths and satisfies $f(x+a\mathbf 1)=f(x)+a$. Consequently each is 1-Lipschitz for the sup norm. Pointwise convergence then implies local uniform convergence. The last estimate is the mean-field lower bound on $m$ in [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050).

At shape differentiability points set

$$
 P(f)=(\partial_1 f,\partial_2 f,1-\partial_1 f-\partial_2 f).
$$

This is the gradient in all three log couplings, a probability vector. Write $P=P(T)$, $P^Q_u=P(T^Q_u)$. At a $C^1$ level with positive radial derivative the implicit function theorem gives

$$
 (P^Q_u)_i=
 \left.\frac{K_i\partial_{K_i}Q(K)}
 {\sum_j K_j\partial_{K_j}Q(K)}\right|_{K=e^{-T^Q_u(s)}J(s)}.                 \tag{2}
$$

For $\chi$ this holds everywhere. For the other observables our conclusions use the threshold slopes, with (2) whenever justified.

If a local infinite-volume comparison holds for changes $e_i-ce_j$ of the couplings with $c>0$, then every such $p=P(f)$ obeys $p_i/J_i\ge c\,p_j/J_j$ where the comparison applies around the corresponding threshold. Indeed, vary $J$ along that vector and apply the comparison at inverse temperatures arbitrarily close above the infimum. For the critical threshold itself use the test $m>0$. For $\chi,\xi_b$ each finite level is already reached below criticality by §5. Differentiate the resulting nondecrease of $f$. The [infinite-volume comparison](consequences.md) gives $c=1/180$ inside the stated box. For an infinite-volume comparison obtained from local estimates, see [Yu, §§5–6](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md). The following conclusions need only ordinary monotonicity.

## 2. A joint constraint at fixed ratios

**Theorem.** Fix any finite list of $d$ observables from the table, allowing repetitions, with arbitrary preassigned level sequences $u_{a,n}\to\infty$ for $a=1,\ldots,d$. For almost every fixed shape $s$, the diagonal vector
$(P(s),\ldots,P(s))$ belongs to the convex hull of the cluster points of

$$
 Y_n(s)=\big(P^{Q_1}_{u_{1,n}}(s),\ldots,P^{Q_d}_{u_{d,n}}(s)\big).          \tag{3}
$$

Thus at most $2d+1$ cluster points suffice, with common weights and common subsequences for all observables. One full-measure set works for any countable collection of such lists. In particular, if a normalized susceptibility response has a radial limit on a measurable set, its limit is the corresponding critical-temperature elasticity almost everywhere there. The same identification holds for any convergent linear projection of (3).

**Proof.** The graphs are Lipschitz, so all listed gradients exist together almost everywhere by Rademacher's theorem. Local uniform convergence and integration by parts against smooth tests give weak-star convergence $P^Q_u\rightharpoonup^*P$ in $L^\infty_{\rm loc}$, using the uniform bound to extend to compactly supported $L^1$ tests. For a rational linear functional $L$ and a bounded measurable set $A$, Fatou's lemma for a uniformly bounded sequence gives

$$
 \int_A\liminf_n L(Y_n)
 \ \le\ \int_A L(P,\ldots,P)
 \ \le\ \int_A\limsup_n L(Y_n).
$$

As $A$ is arbitrary these inequalities hold pointwise almost everywhere, simultaneously for all rational $L$. Compactness, approximation of real coefficients and separation of convex sets give (3). The affine dimension is at most $2d$, so Carathéodory's theorem applies. A pointwise radial limit for $\chi$ is also a limit along the levels $u=n$, which proves its identification.

The same proof works after restricting each graph to **any preassigned locally Lipschitz curve** $s=s(r)$, replacing the vectors by derivatives of the restricted functions with respect to $r$. This assertion holds for almost every $r$ on the chosen curve, including the family $J=(e^r,1,1)$ with two equal couplings. It does not require that the ambient gradients exist along that curve.

For susceptibility, continuity in $u$ makes each scalar projection converge to its target along a sequence tending to infinity. Use the liminf and limsup bounds at integer levels and interpolate between them. In the family $(e^r,1,1)$ the last two response weights coincide by symmetry, so at almost every $r$ one sequence approaches the **full** target vector

$$
 \left(T'(r),\frac{1-T'(r)}2,\frac{1-T'(r)}2\right),
 \qquad T'(r)=\frac{d}{dr}T(r,0).
$$

For general shapes the convex hull statement alone does not give a single sequence for the full vector.

**A common averaging sequence.** For countably many prescribed level sequences, observables and curve restrictions as above, there is one subsequence $n_j$ independent of the shape such that

$$
 \frac1N\sum_{j=1}^N P^Q_{u_{Q,n_j}}(s)\ \longrightarrow\ P(s)
 \quad\text{at almost every fixed }s.                                    \tag{3a}
$$

The corresponding restricted derivatives converge in the same averaged sense at almost every parameter on each chosen curve. To prove this, enumerate the scalar errors (response minus target), restricting to bounded boxes or compact parameter intervals in countable exhaustions. Each error sequence $h_{a,n}$ is uniformly bounded in $n$ and converges weakly to zero in $L^2$ on its domain. Inductively select $n_j$ so that
$|\langle h_{a,n_j},h_{a,n_i}\rangle|\le 2^{-j}$ whenever $a\le j$ and $i<j$. For each $a$, the squared $L^2$ norm of the first $N$ errors averaged along this subsequence is $O_a(1/N)$ by expanding the square. At $N=k^2$ these bounds are summable, giving pointwise convergence to zero almost everywhere. Boundedness fills the gaps between squares. This is the elementary Hilbert space subsequence argument for Cesàro convergence.

**Allowing a small change of ratios.** At every differentiability point $s$ of $T$, a single nearby shape realizes the full vector asymptotically on *every* sufficiently high susceptibility level. More precisely, put $\epsilon_u=\sup_{|h|\le1}|T^\chi_u(s+h)-T(s+h)|$. Given $r_u\downarrow0$ with $\epsilon_u=o(r_u)$, there are $|h_u|<r_u$ with $P^\chi_u(s+h_u)\to P(s)$. To see this, set

$$
 a_u=2\epsilon_u+\sup_{|h|\le r_u}|T(s+h)-T(s)-\nabla T(s)\cdot h|.
$$

Minimize $T^\chi_u(s+h)-\nabla T(s)\cdot h+2a_u|h|^2/r_u^2$ on the closed ball. The boundary value exceeds the center by at least $a_u>0$. At an interior minimizer the two gradients differ by at most $4a_u/r_u=o(1)$.

## 3. A fixed-pair criterion using only off-critical levels

For each observable set $D_u=|T^Q_u-T|$ and $w_u=|T^Q_u-T^Q_{2u}|=D_u-D_{2u}$. The widths do not involve $T$. At two fixed shapes $s_0,s_1$, suppose the upper logarithmic thermal power is finite at one endpoint, and for every $\eta>0$ and all sufficiently large real $u$,

$$
 e^{-\eta u}w_u(s_0)\le w_u(s_1)\le e^{\eta u}w_u(s_0).                   \tag{4}
$$

Then the two lower powers agree and the two upper powers agree, even if the powers have no limits. The finiteness hypothesis is automatic for $m$ by (1).

For $\chi$, $w_u>0$, and along any piecewise $C^1$ shape path $\Gamma$ from $s_0$ to $s_1$ one has

$$
 \log\frac{w_u(s_1)}{w_u(s_0)}
 =\int_\Gamma\frac{(P^\chi_u-P^\chi_{2u})_{1:2}}{w_u}\cdot ds.             \tag{5}
$$

Thus a sublinear signed integral in (5) suffices under the finiteness hypothesis. Conversely if finite positive powers $\gamma_0,\gamma_1$ exist, the integral divided by $u$ tends to $1/\gamma_0-1/\gamma_1$. Weak-star convergence in §2 by itself gives no control after division by the vanishing width.

**Proof.** Use $t=|\log(\beta/\beta_c)|$ as thermal distance, asymptotically equivalent to $|\beta/\beta_c-1|$. Let $W(t)$ be $-\log m$, $\log\chi$ or $\log\xi_b$ on the corresponding side. The lower and upper powers are the liminf and limsup of $W(t)/\log(1/t)$ as $t\downarrow0$. They equal the liminf and limsup of

$$
 \frac{u}{\log(1/D_u)}\qquad (u\to\infty).                                 \tag{6}
$$

Indeed $t<D_u$ gives $W(t)\ge u$ and $t>D_u$ gives $W(t)\le u$. Taking $t=D_u/2,2D_u$ bounds the inverse envelopes by the direct ones. At a given $t$ use $u=W(t)\pm1$ to bound the direct envelopes by the inverse ones. This also handles possible plateaus or jumps.

Assume the first endpoint has finite upper power. Equation (6) gives $D_v(s_0)\le e^{-a v}$ for all large $v$ and some $a>0$. For $0<\theta<1$ and $\eta<a\theta$, telescoping (4) over $v=2^j u$ gives

$$
 D_u(s_1)\le \sum_{j\ge0} e^{\eta v}w_v(s_0)
 \le D_u(s_0)^{1-\theta}\sum_{j\ge0}e^{-(a\theta-\eta)2^j u}.
$$

The sum tends to zero, so the second upper power is finite too. Reversing the endpoints and taking $\theta\downarrow0$ shows that the two logs in (6) have ratio tending to one. Equation (5) is integration of the log width. If $\gamma_i\in(0,\infty)$ exists then $D_u(s_i)=\exp[-u/\gamma_i+o(u)]$, hence $w_u(s_i)/D_u(s_i)\to1$. This proves the converse.

## 4. Exceptional sets for drifting ratios

In [Yu, §7](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md), the centers where an $O(t)$ drift can exit the thermal power interval have Lebesgue measure zero. The exceptional set is in fact **a countable union of upper porous sets**. Here an upper porous set has, around each of its points, arbitrarily small balls containing a disjoint subball of a fixed positive relative radius.

Use the same logarithmic distance as in §3 and write $W(s,t)$ for the observable there. The log critical coupling vector $\log J(s)-T(s)\mathbf1$ varies by at most $2\|s-s'\|_\infty$. Hence

$$
 W(s',2t)\le W(s,t)\le W(s',t/2)
 \quad\text{if }\|s-s'\|_\infty\le t/4.                                 \tag{7}
$$

For rational $q$ and integer $k\ge2$ take the set $A$ where $W(s,t)\le q\log(1/t)$ for every $0<t<1/k$, or its lower-bound counterpart. If a sequence $\|s_n-s\|_\infty\le Ct_n$ violates the upper power interval at $s$, choose $q$ strictly between the upper power and the violating limsup. Then $s\in A$ for some $k$, whereas along a subsequence $B_\infty(s_n,t_n/4)$ misses $A$ by (7) and $\log(2/t_n)/\log(1/t_n)\to1$. The hole lies in $B_\infty(s,(C+1)t_n)$. The lower violation is identical using the other side of (7). Group the offending centers by observable, side, $q,k$ and integer $C$. Each group lies in its own $A$ and has holes of relative radius $1/[4(C+1)]$ at arbitrarily small scales. The proof also works in the parameter interval of a prescribed Lipschitz path, with (7) adjusted by its Lipschitz constant and drift measured in that parameter.

## 5. Ising inputs and regularity checks

[Duminil-Copin and Tassion, Theorem 2.1 and Proposition 2.2](https://arxiv.org/pdf/1502.03050) give subcritical exponential decay, the ordered lower bound in (1) and critical divergence of susceptibility. [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4 and §3.3](https://arxiv.org/pdf/1311.1937) give zero critical magnetization and the infrared bound. Coordinate reflections preserve the interactions, the crossing kernels have positive eigenvalues $2\cosh K_i,2\sinh K_i$, and the Fourier energy is comparable to $|k|^2$ near zero, with integrable reciprocal in three dimensions. Spin ordering gives uniqueness up to and including criticality because the extremal one-site means coincide. Finite-volume plus means decrease to $m$, giving upper semicontinuity, and free correlations increase to $G$, giving left continuity along increasing rays. Thus $m\downarrow0$ from the ordered side and $\chi\uparrow\infty$ from the disordered side. At high temperature the sum over simple paths with weights $\prod_{e\in\text{path}}\tanh K_e$ bounds $G$ from above by the usual even-subgraph expansion, so $\chi\to1$ and $\xi_b\to0$.

**Regular susceptibility levels.** On any sufficiently small closed subcritical box use the subcritical upper corner for domination. In finite free volume,

$$
 0\le\operatorname{Cov}(\sigma_0\sigma_z,\sigma_a\sigma_b)
 \le G(0,a)G(z,b)+G(0,b)G(z,a).
$$

The lower bound is Griffiths. For the upper bound, in the current expansion of the four-spin moment times the empty moment, the four labelled sources admit a pairing by connected paths in the sum of the currents. A coincident pair can use an empty path. For each pairing, switching along one path sends the contributing terms to the product of the two pair moments, as in [Duminil-Copin and Tassion, Lemma 2.5](https://arxiv.org/pdf/1502.03050). At fixed total current one uses labelled edge copies. The binomial number of assignments accounts for the factorial denominators, and switching on a path chosen from the total current preserves this counting measure. Summing over pairings and subtracting the direct product proves the bound. The upper bound summed over $z$ and $b=a+e_i$ over all $a$ is at most twice the upper corner susceptibility squared. Each fixed finite spin moment converges locally uniformly on the box by uniqueness and compactness of Gibbs measures with continuous finite-range specifications. Consequently the termwise differentiated susceptibility series converges locally uniformly. Thus $\chi$ is $C^1$, and each directional derivative is positive by the term $a=0,b=z=e_i$, equal to $1-G(e_i)^2>0$ by finite energy.

The same estimate gives $d\chi/d\beta\le2(\sum_i J_i)\chi^2$. Integrating the derivative of $1/\chi$ up to criticality yields $\chi\ge1/[2(\sum_i J_i)(\beta_c-\beta)]$, so $\underline\gamma\ge1$. This does not bound the upper power from above.

**Directional length bounds.** Here are details since anisotropy prevents identifying the axes by symmetry. Put $\rho(z)=1/\xi_z$, with $\rho(0)=0$. Griffiths gives $G(x+y)\ge G(x)G(y)$, so $\rho$ is subadditive, homogeneous over positive integers and bounded below by a positive multiple of $|z|_1$ subcritically. We have $G(z)\le e^{-\rho(z)}$ and $\rho(z)\ge |z_i|\rho(e_i)$ by reflection in the other coordinates. Set

$$
 S_n=\sum_{z:z_i=n}G(z),\qquad r=e^{-\rho(e_i)}.
$$

Then $S_n^{1/n}\to r$. The axis term gives the lower bound. For the upper bound interpolate the two lower estimates on $\rho$ with weights $\varepsilon,1-\varepsilon$, sum the resulting exponential tail and send $\varepsilon$ to zero.

Reflection positivity gives $S_{n+1}^2\le S_nS_{n+2}$ for every $n\ge0$. Indeed use Cauchy–Schwarz for the reflected pairing of two sums over congruent plane squares at distances $n/2$ and $n/2+1$ from a site or bond reflection plane. Divide each pairing by the square's cardinality and exhaust the plane by summability. Site reflection positivity follows by conditioning on the plane, and bond reflection positivity follows from the crossing kernels above. Thus $S_{n+1}/S_n$ increases to $r<1$. Write $\Delta_n=S_n-S_{n+1}$. Then $\Delta_{n+1}\le r\Delta_n$, and

$$
 \widehat G(\pi e_i)=\sum_{n\ge0}(-1)^n\Delta_n
 \ge\frac{1-r}{1+r}S_0
 \ge\left(\frac{1-r}{1+r}\right)^2\chi .
$$

The first inequality groups successive pairs, and the second uses $S_n\le S_0r^n$. The subcritical infrared bound gives $\widehat G(\pi e_i)\le C/K_i$ with an absolute constant. Indeed the infinite-volume quadratic form in [§3.3, (3.13)–(3.17)](https://arxiv.org/pdf/1311.1937) gives the Fourier bound almost everywhere by density of trigonometric polynomials, hence everywhere off zero by continuity. Divergence of $\chi$ forces each $r\uparrow1$. Finally $\rho(b)\le\sum_i|b_i|\rho(e_i)$ proves the assertion for every fixed $b$.

In the opposite direction, $S_{n+m+1}\le K_i S_n S_m$ for $n,m\ge0$. For a short proof take a finite free box and $x_i=n+m+1$. In the current sum for $G(x)$ times the empty moment, every current with sources $0,x$ has a simple path between them. Choose a forward crossing $a\to a+e_i$ of that path with $a_i=n$. Removing one copy of this edge leaves $0$ connected to $a$, and the original weight is at most $K_i$ times the reduced weight. For a fixed edge the reduced current determines the original. Sum over possible crossings and use the switching lemma on $0,a$ to bound $G(x)$ by
$K_i\sum_{a:a_i=n}G(0,a)G(a+e_i,x)$. Exhaust the lattice and sum over $x$ in the target plane. Hence $K_i S_{n-1}$ is submultiplicative for $n\ge1$, with limiting $n$-th root $r$, so $S_n\ge r^{n+1}/K_i$. Altogether

$$
 \frac{r(1+r)}{K_i(1-r)}
 \le \chi \le \frac{C}{K_i}\left(\frac{1+r}{1-r}\right)^2 .
$$

On compact positive coupling sets and near criticality this implies $\sqrt\chi\lesssim_b\xi_b\lesssim_b\chi$ by the two comparisons of $\rho(b)$ with the axis masses above. Thus the lower powers satisfy $\underline\gamma/2\le\underline\nu_b\le\underline\gamma$ and the same holds for the upper powers. Finiteness of any one upper disordered power in §3 implies finiteness of the rest at that endpoint.
