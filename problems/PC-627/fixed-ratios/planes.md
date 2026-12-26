# Plane susceptibilities and correlation lengths for unequal Ising couplings

This note addresses [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/). It concerns spatial directions for any fixed positive coupling ratio and gives an observable criterion for comparing two such ratios. The criterion remains to be established in general.

## 1. Results

Take the zero-field Ising ferromagnet on $\mathbb Z^3$ with spins $\sigma_x=\pm1$ and one term $K_i\sigma_x\sigma_{x+e_i}$ in the log weight for each bond in direction $i$. Write $K_i=\beta J_i$, $J_i>0$. Let $\beta_c(J)$ be the threshold of positive spontaneous magnetization in the plus state. For $0<\beta<\beta_c(J)$ use the infinite-volume free correlation $G(x)=\langle\sigma_0\sigma_x\rangle$ and define

$$
\chi=\sum_x G(x),\qquad
S_i(n)=\sum_{x_i=n}G(x),\qquad B_i=S_i(0),\qquad
\xi_i^{-1}=\lim_{n\to\infty}-\frac{\log G(ne_i)}n .
$$

Here $B_i$ is a plane susceptibility. It uses the correlations of the full three-dimensional model. Write $r_i=\exp(-1/\xi_i)$.

**Plane theorem.** For every $n\ge0$,

$$
\tfrac12 B_i r_i^n \ \le\ S_i(n)\ \le\ B_i r_i^n .
\tag{1}
$$

Consequently, for $\xi_i\ge 1$,

$$
\xi_i \le \chi/B_i \le 3\xi_i,\qquad
\left(\frac{\sum_x |x_i|^pG(x)}{\chi}\right)^{1/p}\asymp_p \xi_i
\quad(0<p<\infty).
\tag{2}
$$

In particular the directional exponential and corresponding moment lengths have the same lower and upper logarithmic powers. The moment here measures the displacement **projected onto axis $i$**.

**Growth theorem.** Fix distinct axes $i,j$. For $\beta\le\beta'<\beta_c(J)$ with $\xi_i(\beta),\xi_j(\beta)\ge1000$,

$$
\frac{B_i(\beta')}{B_i(\beta)}
\ \ge\ c\left(\frac{\xi_j(\beta')}{\xi_j(\beta)}\right)^{1/13}
\tag{3}
$$

with an absolute $c>0$. For each fixed $J$ and $\beta$ close enough to $\beta_c(J)$ this implies

$$
c_J\sqrt{\chi}\le \xi_i\le C_J\chi^{25/26},\qquad
c_J\chi^{1/26}\le B_i\le C_J\sqrt{\chi}.
\tag{4}
$$

The upper length power improves the exponent $1$ on $\chi$ in [the earlier directional estimates, §5](https://github.com/fykuang02/PC-627/blob/465a412d89dd289be4a3969f1df768d729098a6f/levels.md). No optimality is claimed. Only reflections perpendicular to coordinate axes are needed. No rotational invariance, critical exponent, simulation estimate or numerical critical coupling is an input.

## 2. Basic facts about planes

We use [Duminil-Copin and Tassion, Theorem 2.1 and the proof of Proposition 2.2](https://arxiv.org/pdf/1502.03050) for subcritical exponential decay and divergent critical susceptibility. In Proposition 2.2 the lower bound by finite free moments on successive shells also applies to the infinite free correlations. Their left continuity at $\beta_c$ follows by taking the supremum over free boxes and interchanging two increasing limits. Thus $\chi\uparrow\infty$. Below criticality the plus and minus means agree and spin ordering gives uniqueness. Local correlations are then continuous in $\beta$ by compactness and the finite-range Gibbs equations. Subcritical exponential decay at the upper endpoint of a compact subcritical interval dominates the sums throughout that interval by Griffiths monotonicity.

The Griffiths inequalities imply $G(x+y)\ge G(x)G(y)$, giving the limit in the definition of $\xi_i$ by subadditivity. Positivity and finiteness of $\xi_i$ follow from the contribution of a single Ising chain and subcritical exponential decay. Reflecting the transverse coordinates gives $G(2ne_i)\ge G(x)^2$ when $x_i=n$, whence $G(x)\le r_i^n$ for $n\ge0$. Interpolating this estimate with $G(x)\le C_\beta e^{-c_\beta|x|_1}$ gives

$$
G(ne_i)\le S_i(n)\le C_{\beta,\epsilon} r_i^{(1-\epsilon)n}
\qquad (0<\epsilon<1).
$$

Hence $\lim_n S_i(n)^{1/n}=r_i$.

Coordinate reflections in planes through sites give reflection positivity by conditioning on the plane. Across midpoints of bonds the two-by-two crossing matrix has eigenvalues $2\cosh K_i,2\sinh K_i>0$, so factoring each crossing kernel also gives reflection positivity. One can first use symmetric finite boxes and then exhaust. For two sums over congruent transverse squares at distances $n/2$ and $n/2+1$ from the reflecting plane, reflected Cauchy–Schwarz gives

$$
S_i(n+1)^2\le S_i(n)S_i(n+2).
$$

Indeed divide the two-point sums by the square's area and let its side tend to infinity. Each fixed transverse offset has overlap fraction tending to one, and the correlations are summable. The ratios $S_i(n+1)/S_i(n)$ increase to $r_i$. This proves the upper bound of (1), in fact $S_i(n+k)\le r_i^n S_i(k)$ for $n,k\ge0$.

We also need $G(x)$ nonincreasing in $|x_i|$ at fixed transverse displacement. To compare positions at heights $n,n+1$ for $n\ge0$, reflect across height $n+1/2$. In a symmetric free box pair the two halves into configurations $\sigma,\tau$ on the lower half. Conditional on the disagreement set $\{\sigma\ne\tau\}$, crossing interactions are constants and the first spins on this set and its complement are independent zero-field ferromagnets with doubled couplings. The difference of the two correlations is half the expectation of $(\sigma_0-\tau_0)(\sigma_x-\tau_x)$ for $x_i=n$. Conditional on the set, that product either vanishes or has nonnegative expectation by Griffiths. Exhaustion proves the claim.

## 3. A lower bound by predicting a whole layer

The argument uses the projection idea of [Wang, §5.2, Lemma 5.1 and (5.5)](https://hexagonmath.org/pdf/2612.02303v2). See also [Huang, §3.1, Theorem 3.1](https://hexagonmath.org/pdf/2612.02399v2) for a related constrained prediction argument. These are preprints. We give the details needed here. The key change from predicting two single spins is to test matching squares whose side goes to infinity at a fixed subcritical temperature.

In a finite zero-field ferromagnet let $P$ be a set of observed sites and $Y$ a fixed linear combination of spins. Put

$$
R=\min_{b\in\mathbb R^P}
  \left\langle\left(Y-\sum_{x\in P}b_x\sigma_x\right)^2\right\rangle.
$$

**Prediction inequality.** Increasing any coupling with an endpoint in $P$ decreases $R$ weakly. To see this, write $W$ for the optimal residual. The covariance matrix on $P$ is positive definite by full support, so the minimizer is smooth and $\langle W\sigma_x\rangle=0$ on $P$. Differentiating at an edge $uv$ with $u\in P$, the coefficient derivatives therefore vanish, leaving

$$
\partial_{K_{uv}}R=\operatorname{Cov}(W^2,\sigma_u\sigma_v).
$$

For the tilt by $e^{tW}$, holding $W$ fixed, [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243) shows that $\operatorname{Cov}_t(\sigma_u,\sigma_v)$ is maximal at zero even for signed fields. Its second derivative there is

$$
\operatorname{Cov}(W^2,\sigma_u\sigma_v)
-2\langle W\sigma_u\rangle\langle W\sigma_v\rangle .
$$

The second term vanishes. This proves the prediction inequality.

Fix axis $i$, omitting it from the subscripts. Take $P$ at height zero. For $m\ge1$ let $Y_+,Y_-$ be sums over the same transverse square $D$ at heights $m,-m$ respectively, divided by $\sqrt{|D|}$. Take $Y=Y_++Y_-$. In a large finite free box delete all edges between heights $-1$ and $0$. The two sums now lie in disconnected parts. The zero predictor costs at most $\langle Y_+^2\rangle+\langle Y_-^2\rangle$ evaluated in the original box, by nonnegativity of the coefficients and Griffiths monotonicity. Restoring the removed bonds can only reduce the optimal residual. If $\Pi_P$ denotes the orthogonal projection onto the linear span of the observed spins in the original measure, it follows that

$$
2\langle Y_+Y_-\rangle\le \|\Pi_P Y\|_2^2 .
\tag{5}
$$

Here are details for the limit in (5). For fixed $D$ first let the finite box exhaust the lattice. Denote by $C$ the covariance on the infinite plane and extend each finite plane covariance by the identity on missing sites of $\ell^2(\mathbb Z^2)$. All these operators have uniformly bounded norms at the fixed subcritical couplings by the summable majorant $G$. They have a common positive lower bound. Indeed, condition on one parity class of the full lattice. The remaining spins are independent with individual variances at least $\operatorname{sech}^2(2\sum_j K_j)$. Choose the remaining parity class carrying at least half the squared coefficients. Thus on the plane the lower bound is $\tfrac12\operatorname{sech}^2(2\sum_j K_j)$. Columnwise convergence in $\ell^2$ follows by domination, hence strong operator convergence by density. The inverse operators also converge strongly by the resolvent identity and the uniform lower bound. The vectors of correlations of $Y$ with the plane converge in $\ell^2$ by the same domination. This justifies using the limiting quadratic form of $C^{-1}$ for the squared projection norm.

Let $H_m$ be convolution on the transverse plane by $y\mapsto G(m,y)$ in coordinates with $i$ first. In particular $H_0=C$. With $f_D=\mathbf 1_D/\sqrt{|D|}$ the resulting inequality is

$$
2(f_D,H_{2m} f_D)\le 4(H_m f_D,C^{-1}H_m f_D).
$$

For each fixed $m$, $\|H_m f_D-S(m)f_D\|_2\to0$ as the square grows, because each fixed translate of $f_D$ differs from it by $o(1)$ in $\ell^2$ and the convolution weights are summable. The inverse bound gives $\|C^{-1}f_D-f_D/B\|_2\to0$. Therefore

$$
S(2m)\le \frac{2S(m)^2}{B}.
$$

Iterating gives $2S(2^k m)/B\le(2S(m)/B)^{2^k}$. Taking $2^k$-th roots and passing to the limit proves the lower bound of (1). At $m=0$ it is immediate.

Summation yields $\tfrac12\coth(1/(2\xi_i))\le\chi/B_i\le\coth(1/(2\xi_i))$. The lower bound is at least $\xi_i$, and the upper bound is at most $1+2\xi_i$. The moment assertion follows by summing $n^p e^{-n/\xi_i}$, which is comparable to $\xi_i^{p+1}$ for $\xi_i\ge1$. Also $-n^{-1}\log(S_i(n)/B_i)$ approximates $1/\xi_i$ to within $\log(2)/n$. This uniform error and continuity of the plane sums prove continuity of each subcritical $\xi_i$. Griffiths gives its monotonicity along increasing couplings.

## 4. Growth from disjoint annuli on a plane

Give $X\in\mathbb Z^3$ probability mass $G(x)/\chi$. For each axis $k$,

$$
\Pr(|X_k|\le a\xi_k)\le 2a+1/\xi_k,\qquad
\Pr(|X_k|>a\xi_k)\le(1+1/\xi_k)e^{-a}\qquad(a\ge0).
$$

The first estimate uses $S_k(n)\le B_k\le\chi/\xi_k$. For the second take $N=\lfloor a\xi_k\rfloor+1$, sum $S_k(N+l)\le r_k^N S_k(l)$ for $l\ge0$, and use $2\sum_{l\ge0}S_k(l)=\chi+B_k$.

For $\xi_i,\xi_j\ge1000$, a union bound gives

$$
\Pr\left(|X_i|\le\frac{\xi_i}{4},\ \frac{\xi_j}{64}<|X_j|\le5\xi_j\right)
\ge 1-\frac1{32}-\frac1{1000}
-\frac{1001}{1000}(e^{-5}+e^{-1/4})
>\frac9{25}\frac{501}{1000}.
$$

For example $e^{-5}<7/1000$ and $e^{-1/4}<779/1000$ by the positive series for the corresponding exponentials, through degrees 9 and 4 respectively. The slab has at most $501\xi_i/1000$ integer heights. The central height maximizes the sum at fixed transverse coordinates by §2. Since $\chi/\xi_i\ge B_i$, this proves

$$
\sum_{\substack{x_i=0\\ \xi_j/64<|x_j|\le 5\xi_j}}G(x)
\ge\frac9{25} B_i .
\tag{6}
$$

Choose $\beta_0=\beta\le\beta_1\le\cdots\le\beta_N\le\beta'$ with
$\xi_j(\beta_l)=320^l\xi_j(\beta)$, taking $N=\lfloor\log_{320}(\xi_j(\beta')/\xi_j(\beta))\rfloor$. Such choices exist by continuity. The annuli in (6) for these temperatures are disjoint, including at their common endpoints because of the strict inner inequality. By Griffiths each earlier contribution can be bounded using the correlations at $\beta_l$. Thus for $A_l=\sum_{k=0}^l B_i(\beta_k)$ we have $B_i(\beta_l)\ge(9/25) A_l$ and $A_l\ge(25/16) A_{l-1}$ for $l\ge1$. Consequently

$$
B_i(\beta')\ge\frac9{25}\left(\frac{25}{16}\right)^N B_i(\beta).
$$

Since $(25/16)^{13}>320$, (3) follows with $c=(9/25)(16/25)$. The argument even works between coordinatewise ordered positive subcritical vectors of couplings for which the starting lengths satisfy the stated size requirement, by interpolating along the segment.

## 5. Susceptibility powers and comparison at different fixed ratios

For clarity we supply the infrared estimate needed for (4), using only the single frequency $\pi e_i$. For background see [Aizenman, Duminil-Copin and Sidoravicius, §3.3](https://arxiv.org/pdf/1311.1937). In an even periodic box define

$$
Z(h)=\sum_\sigma \exp\left[-\tfrac12\sum_{uv} K_{uv}
 ((\sigma_u-h_u)-(\sigma_v-h_v))^2\right].
$$

This sum is maximized at a constant $h$. Indeed a maximum exists modulo constants by coercivity. Across two opposite bond planes bisecting the torus, Cauchy–Schwarz gives $Z(h)^2\le Z(h_+)Z(h_-)$ for the two reflected copies of the half profiles, since the crossing kernels $e^{-K(a-b)^2/2}$ are positive definite. Choose a maximizer with the fewest unequal nearest-neighbour values. If one edge had unequal values, bisect through that edge. Both reflected profiles would maximize $Z$, and the sum of their unequal-edge counts would be strictly less than twice the original count, a contradiction.

Write $L$ for the weighted graph Laplacian with edge weights $K_{uv}$. Expanding $Z(th)$ at zero gives $\langle(\sigma,Lh)^2\rangle\le(h,Lh)$. Pass to the infinite volume for finite-support $h$ by uniqueness, then take $h(x)=(-1)^{x_i}$ in a growing cube and zero elsewhere. The error $Lh-4K_i h$ is bounded and supported in a layer of negligible relative volume. Since the covariance operator has norm at most $\chi$, dividing by volume and taking the limit gives $\widehat G(\pi e_i)\le 1/(4K_i)$.

Conversely, let $\Delta_n=S_i(n)-S_i(n+1)$. The ratios in §2 give $0\le\Delta_{n+1}\le r_i\Delta_n$. Grouping the alternating sum into consecutive pairs,

$$
\widehat G(\pi e_i)=\sum_{n\ge0}(-1)^n\Delta_n
\ \ge\ \frac{1-r_i}{1+r_i} B_i
\ \ge\ \left(\frac{1-r_i}{1+r_i}\right)^2\chi .
$$

Hence $\chi\le(1+2\xi_i)^2/(4K_i)$. In particular all $\xi_i\to\infty$ and $\xi_i\gtrsim_J\sqrt\chi$ near the transition. Fix a starting temperature with all lengths at least 1000. Equations (2) and (3) give $B_i\gtrsim_J\xi_j^{1/13}\gtrsim_J\chi^{1/26}$ for $j\ne i$, and then (4).

Write $t=1-\beta/\beta_c(J)$ and take the liminf and limsup of $\log Q/\log(1/t)$ for each divergent $Q$. Denote these powers by $\underline\gamma,\overline\gamma$ for $\chi$ and $\underline\nu_i,\overline\nu_i$ for $\xi_i$. We have

$$
\frac12\underline\gamma\le\underline\nu_i\le\frac{25}{26}\underline\gamma,\qquad
\frac12\overline\gamma\le\overline\nu_i\le\frac{25}{26}\overline\gamma .
$$

In fact $\chi\gtrsim_J\xi_i\xi_j^{1/13}$ for each ordered pair of distinct axes. For a fixed nonzero lattice vector $b$ define $\xi_b=1/\rho(b)$, where $\rho(b)=\lim_{n\to\infty}-\log G(nb)/n$. The bounds in (4) on $\xi$ extend to $\xi_b$ with constants $c_{J,b},C_{J,b}$ allowed to depend on $b$. In particular $\xi_{m e_i}=\xi_i/m$ for positive integers $m$. Indeed the inverse length $\rho(b)$ is subadditive and integer-homogeneous by Griffiths, and invariant under coordinate sign changes. Therefore

$$
\max_i |b_i|/\xi_i\le \rho(b)\le\sum_i |b_i|/\xi_i .
$$

Finally, at two fixed shapes $J,J'$ take the same reduced distance $t$ from their respective transitions. Equation (2) proves the bounded-error identity

$$
\log\frac{\xi_i(J,t)}{\xi_i(J',t)}
=\log\frac{\chi(J,t)}{\chi(J',t)}
-\log\frac{B_i(J,t)}{B_i(J',t)}+E_i(t),
\qquad |E_i(t)|\le\log 3
$$

for all sufficiently small $t$. Thus once the susceptibility ratio has logarithm $o(\log(1/t))$, the same comparison for each axial length is equivalent to the corresponding comparison for the plane sum. This criterion uses sums of nonnegative correlations in place of large-distance decay rates. It also shows that, within one model, bounded ratios of axial lengths are equivalent to bounded ratios of the corresponding plane susceptibilities, allowing both orders of the ratios. The growth estimate (3) supplies no matching upper bound on the relative growth of the different plane sums. Neither equality of the axial powers at unequal couplings nor equality across different fixed coupling ratios has been established here.

## Appendix. An exponential relative error for the free cube

Independently of the growth argument, let $Z=\max_i\xi_i$, $Q_R=[-R,R]^3\cap\mathbb Z^3$ and $\chi_R=\sum_{x\in Q_R}\langle\sigma_0\sigma_x\rangle_{Q_R}$ with free boundary. We show that for every integer $R\ge4$,

$$
0\le 1-\frac{\chi_R}{\chi}
\le 6e^{-R/(4Z)}+48 e^{-R/(2Z)} .
\tag{A1}
$$

The benefit here is a bound independent of the size of the face and of the susceptibility. We use the positive-coefficient argument of [Huang, Theorem 3.1, equations (3.1)–(3.6)](https://hexagonmath.org/pdf/2612.02399v2#page=19), detailed below.

**Deleting a set.** For a nonnegative linear combination $U$ of spins supported off a set $P$ in a finite graph, let $p_P(U)$ be the supremum of $\langle U V\rangle/\|V\|_2$ over nonzero linear combinations $V$ of spins in $P$ with nonnegative coefficients, or zero for empty $P$. Then

$$
0\le\langle U^2\rangle-\langle U^2\rangle_{\text{delete }P}
\le p_P(U)^2
\le\sum_l p_{P_l}(U)^2 \qquad (P=\bigcup_l P_l).
\tag{A2}
$$

For the middle bound minimize $\langle W^2\rangle$ with $W=U-\sum_{x\in P}b_x\sigma_x$ over $b_x\ge0$, and call this minimum $V_*(K)$. For $h_x=\langle W\sigma_x\rangle$ we have $h_x\le0$ on $P$ with equality if $b_x>0$. As the couplings touching $P$ range from zero to their original values, the minimizer varies continuously by uniform positive definiteness on this compact rectangle. Comparing the two minima by using each minimizer as a trial vector in the other yields the envelope derivative even for one-sided variations. The signed-field argument of §3 now gives $\partial_{K_{uv}}V_*\le 2h_u h_v$.

For $\delta>0$ maximize $V_*(K)-\delta\sum_{uv} K_{uv}$ over the rectangle, summing over its variable bonds. At a maximum each positive variable bond can be decreased, hence $2h_u h_v\ge\delta$. This isolates every site with $b_x>0$, where then $h_x=-b_x$ since $U$ vanishes on $P$. Such a site is impossible. Thus $W=U$, implying $h_x\ge0$ by Griffiths, so $h_x=0$ on $P$. There can be no positive variable bond. Let $\delta$ decrease to zero to deduce $V_*(K)\le\langle U^2\rangle_{\text{delete }P}$. Minimizing along nonnegative rays gives $V_*(K)=\langle U^2\rangle-p_P(U)^2$. The left bound of (A2) is Griffiths. For the right bound split any predictor into pieces on a partition subordinate to the cover. Its squared norm dominates the sum of their squared norms by positivity, so Cauchy–Schwarz applies. For fixed finite $P,U$ equation (A2) passes to free exhaustion by finite-dimensional convergence and positive definiteness.

**A distant face.** If $P_l$ lies in a coordinate plane and the support of $U$ lies at least $m$ steps to one side of it, reflected Cauchy–Schwarz gives $p_{P_l}(U)^2\le\langle U\theta U\rangle$ for reflection $\theta$ in that plane. We claim

$$
\langle U\theta U\rangle\le e^{-2m/Z}\langle U^2\rangle .
$$

Translate coordinates so the support is in heights $x_i\ge0$ and the plane is at $-m$. Let $a_n$ be the correlation of $U$ with its reflection in height $-n/2$. This is a positive sum of pairs with axial distances $n+x_i+y_i$ for $x,y$ in the original support. Consequently $\limsup a_n^{1/n}\le r_i$ by §2. Reflected Cauchy–Schwarz applied to $U$ and its one-step translate away from the plane at $-n/2$ gives $a_{n+1}^2\le a_na_{n+2}$. Thus $a_{2m}\le r_i^{2m} a_0$, while ordinary Cauchy–Schwarz gives $a_0\le\langle U^2\rangle$. The zero test is immediate.

**Central rows.** Put $L=\lfloor R/4\rfloor$ and take $U=\sum_{x\in Q_{2L}}\sigma_x$. Delete the six faces of the cube of radius $R-L+1$. This leaves $Q_{R-L}$ as the interior component and each face is at distance at least $R/4$ from the support. By (A2) and the distant-face bound, the sum of the entrywise correlation losses over all pairs in $Q_{2L}$ is at most

$$
6e^{-R/(2Z)}\langle U^2\rangle
\le 6 e^{-R/(2Z)} |Q_{2L}|\chi .
$$

Each loss is nonnegative. Retain only rows $x\in Q_L$ and columns $y\in Q_{2L}$. For every such row its full-space sum over these columns is at least $(1-6e^{-R/(4Z)})\chi$. Indeed it includes all displacements in $Q_L$, and in direction $i$ the excluded tail is at most $2r_i^{L+1}\chi$ by §2. Its sum in the remaining free cube is at most $\chi_R$ since $Q_{R-L}-x\subset Q_R$. Divide the total loss bound by $|Q_L|$ and use $|Q_{2L}|/|Q_L|\le8$ to obtain (A1).
