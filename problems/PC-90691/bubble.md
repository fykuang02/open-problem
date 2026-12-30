# Square integrability or Wick factorization

Under (C) of the [statement](README.md) we prove a dichotomy. Either the separated-point moments obey Wick's rule and the desired conclusion follows directly, or (L) holds. This section uses [Huang v2, §§3.1–3.2, 4.3 and 5.1](https://hexagonmath.org/pdf/2612.02399v2#page=20). We include proofs with finite exhaustion throughout the current estimates. Only an upper bound on a fourth cumulant is needed. In particular we need neither a quantitative lower bound on non-Gaussianity nor the full construction proposed there.

## 1. Predicting from a separating set

For a finite zero-field Ising ferromagnet, write $G$ also for the bilinear form of spin sums. Let $U$ be a nonnegative linear combination of spins and $T$ a subset. Set
$$
 p_T(U)^2=\sup_{L\ne0}\frac{G(U,L)^2}{G(L,L)}
$$
over nonnegative spin sums supported in $T$, with value zero if $T$ is empty. For correlation functions on a deleted graph, set every row and column of a deleted site to zero. Then
$$
 0\le G(U,U)-G_{T^c}(U,U)\le p_T(U)^2,\qquad
 p_{\cup T_j}(U)^2\le\sum_j p_{T_j}(U)^2.                  \tag{1}
$$
For the second assertion partition a predictor into pieces subordinate to the cover. Nonnegative cross terms in its variance and Cauchy–Schwarz give the bound.

For the first assertion let the couplings $J$ on edges incident to $T$ vary independently between zero and the original values. Let $V(J)$ minimize $\mathbb E_J(U-L)^2$ over the same predictors including zero. The positive definite Gram matrix ensures a unique minimizer continuous in $J$, by uniform coercivity on the compact parameter box. For $W=U-L$ at that minimizer set $h_i=\mathbb E_J W\sigma_i$. Thus $h_i\le0$ on $T$ and $h_i=0$ at strictly positive predictor coefficients. Differentiating the minimum in an edge variable gives
$$
 \partial_{J_{ij}}V
 =\operatorname{Cov}_J(W^2,\sigma_i\sigma_j)\le 2h_i h_j.
$$
The derivative follows by bounding each difference with the optimizers at the two endpoints and using their continuity. For the inequality apply [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2). The covariance of spins $i,j$ in any signed external field is at most its zero-field value. The second derivative at zero in the field direction of the coefficients of $W$ is the left side minus $2h_i h_j$.

Maximize $V(J)-\epsilon\sum J_{ij}$ on this box for $\epsilon>0$, summing only the variable couplings. At any positive variable coupling its derivative for $V$ is at least $\epsilon$ by the left variation, hence $h_i h_j>0$. Every site with positive predictor coefficient is therefore isolated and the residual coefficient there is zero. All other residual coefficients are nonnegative. By Griffiths, all $h_i\ge0$, so they vanish on $T$ and no variable coupling is positive. This proves the maximum occurs at zero. Send $\epsilon\downarrow0$. At zero $V=G_{T^c}(U,U)$, while at the original values minimization on rays gives $V=G(U,U)-p_T(U)^2$. The lower bound follows from Griffiths. For fixed finite supports these inequalities pass to free exhaustion, for instance by restricting nonnegative predictors to a simplex, where the variance is bounded below by the diagonal sum of coefficient squares.

## 2. Uniform comparability of critical pairs

Write $Q_r$ for the lattice cube of maximum radius $r$, $\chi_r=\sum_{z\in Q_r}G(z)$, $A_r=\chi_r/r^3$, $g_r=G(re_1)$ for integer $r\ge1$. We use the critical nearest-neighbor estimates of [Aizenman and Duminil-Copin, Proposition 5.1, Theorem 5.6 and Corollary 5.8](https://arxiv.org/pdf/1912.07973#page=27), with critical limits by monotonicity. The axial sequence is decreasing and for $r=\|z\|_\infty\ge1$, $m\ge l\ge1$,
$$
 c r^{-2}\le g_{\|z\|_1}\le G(z)\le g_r\le C A_r,\qquad
 \chi_m\le C(m/l)^2\chi_l .                                 \tag{2}
$$
The bound by $A_r$ follows by averaging on the cube of radius $\lfloor r/3\rfloor$. Constants throughout may change from line to line.

Here are details of the plane argument of [Huang v2, Theorem 3.2](https://hexagonmath.org/pdf/2612.02399v2#page=21). For dyadic $l$ put $P_l=1+\sum_{j\le l}\chi_j/j$ with dyadic $j\ge1$ and let $S_l=Q_l\cap\{x_1=0\}$. Then
$$
 \sum_{z\in S_l}G(z)\asymp P_l,\qquad P_{2l}\le C P_l .
$$
For the upper estimate sum (2) on dyadic shells in the plane. For the lower one, in $P_l$ each $G(z)$ occurs with total weight at most $C/(1+\|z\|_\infty)$. Thus $P_l\le C(1+\sum_{i=1}^l i g_i)$. On the square rim of radius $i$ each of $8i$ points has value at least $g_{2i}$, which suffices by monotonicity and grouping consecutive terms. Doubling follows from (2).

A nonnegative predictor $L$ of coefficient sum $b$ supported in $S_l$ has variance at least $c b^2 P_l/l^2$. Pair it with the sum over $S_{2l}$, whose variance is at most $Cl^2P_l$ and whose pairing with $L$ is at least $cbP_l$. On $\partial Q_m$ the analogous variance lower bound is $c b^2 A_m$, using the sum over $Q_{2m}$.

Take dyadic $R\ge2$ and let $U$ be the sum of spins at $\pm R e_1/2$. The set $S_m\cup\partial Q_m$ separates them when $m\ge2R$. Its deletion loses at least $2g_R$ in variance. The boundary contributes at most $C A_m\to0$ to the squared prediction by the preceding bound and (2). Partition the remaining square into $S_R$ and $S_l\setminus S_{l/2}$ at dyadic $l>R$. The pairing of $U$ with each spin in the part at $l$ is at most $C A_l$. Using (1), then letting $m\to\infty$ along dyadic values, gives
$$
 \frac{g_R}{A_R}\le C\sum_{l=2^j R,\ j\ge0}
 \frac{A_l}{A_R}\frac{\chi_l}{lP_l}
 \le C'\sum_{j\ge0}\min(2^{-j},\chi_R/(RP_R))
 \le C''\sqrt{\chi_R/(RP_R)} .
$$
The middle estimate uses (2) and both $P_l\ge\chi_l/l$ and $P_l\ge P_R$. The last uses the geometric mean.

Given dyadic $r\ge2$, choose dyadic $R\ge r$ with $\chi_R/R$ within a factor $4/3$ of the infimum over the dyadic tail. This is possible since (2) gives $\chi_l\ge c l$. Then $\chi_{2R}\ge 3\chi_R/2$, hence $g_R\ge cA_R$ from the shell. The last display gives $P_r\le P_R\le C\chi_r/r$. Since $P_r-P_{r/2}=\chi_r/r$, iteration gives $\chi_m/\chi_l\ge c(m/l)^{1+\eta}$ for some $\eta>0$, with rounding by (2). Choose a fixed integer $K$ so large that $\chi_{Kr}\ge2\chi_{3r}$ for all $r$. The shell between $3r$ and $Kr$ gives $g_{3r}\ge cA_r$. Thus
$$
 G(z)\asymp A_r \quad(\|z\|_\infty=r\ge1).                  \tag{3}
$$
In particular $b_k^2 A_{\lfloor r_k\rfloor}\asymp1$ by (C). For $1\le j\le M r_k$ one gets $b_k^2 g_j\le C_M(j/r_k)^{-2+\eta}$ by growth and (2). The same bound with $j=1$ holds for $b_k^2 G(0)$ by a constant change. This ensures uniform first-power integrability on compact rescaled sets.

## 3. The fourth cumulant upper bound with a finite cutoff

Let $U$ now be the uniform average of spins in $Q_R$, $h(v)=G(U,\sigma_v)$ and $B_R=\sum_{z\in Q_R}G(z)^2$. With the definition of $J$ in [Collision §1](collision.md), extended by multilinearity, we prove
$$
 J(U,U,U,U)\le C R^3 A_R^4/B_R.                            \tag{4}
$$
By (2) and (3), $h(v)\asymp A_{\max(R,\|v\|_\infty)}$. For $\|v\|_\infty\le2R$ average on a cube of radius $3R$ for the upper bound, and for more distant $v$ all distances are comparable. Thus $h(v)\asymp h(w)$ whenever $\|v-w\|_\infty\le R$, and $\sum_v h(v)^4\le C R^3 A_R^4$ by summing dyadic shells and using $A_{2^j R}\le C 2^{-j}A_R$.

Fix $m\ge 4R$ and use free finite cubes $V$ large enough that $G_V(i,j)\ge G(i-j)/2$ throughout $Q_{3m}$. This is possible for fixed $m$ by monotone convergence. For arbitrary $T\subset V$ let $q_V(v,T)$ be the probability that the component of $v$ in two independent vacuum currents on $V$ meets $T$. We claim
$$
 G_V(U,U)-G_{V\setminus T}(U,U)
 \le C A_m+\frac C{B_R}\sum_{v\in Q_{m+R}}h(v)^2 q_V(v,T). \tag{5}
$$
Indeed deleting $(T\cap Q_m)\cup\partial Q_m$ causes at least as much loss by separation and Griffiths. By (1) the boundary prediction costs $O(A_m)$, as the maximal pairing with $U$ is $O(A_m)$ and the minimal pair among its sites is at least $cA_m$ by (3).

Take a nonnegative predictor $L=\sum_z\lambda_z\sigma_z$ on $T\cap Q_m$. Count $Z_v=\sum_{z\in C_v,\ \|z-v\|_\infty\le R}\lambda_z$ in the two-vacuum component $C_v$. The one-visit identity in [Collision (1)](collision.md) with $i=j=v$ gives
$$
 \sum_{v\in Q_{m+R}} h(v)\mathbb E Z_v
 =\sum_z\lambda_z\sum_{\|v-z\|_\infty\le R}h(v)G_V(v,z)^2
 \ge c B_R G_V(U,L).
$$
The two-visit estimate in the same formula gives
$$
 \sum_{v\in Q_{m+R}}\mathbb E Z_v^2
 \le 2\sum_{z,w}\lambda_z\lambda_w G_V(z,w)
 \sum_{v\in Q_R(z)\cap Q_R(w)}G_V(v,z)G_V(v,w)
 \le 2B_R G_V(L,L)
$$
by Cauchy–Schwarz in $v$ and monotonicity. Since $Z_v$ vanishes on a miss, Cauchy–Schwarz in $v$ and probability bounds the square of the first sum by the second times $\sum h(v)^2 q_V(v,T)$. Optimize in $L$ to get (5).

Sample $x,y$ with weights $U(x)U(y)G_V(x,y)/G_V(U,U)$, where $U(x)$ is the averaging coefficient. Take a **single** current with sources $xy$, and let $T$ be the component of $x$, marked also when $x=y$. Then
$$
 \mathbb E\{G_V(U,U)-G_{V\setminus T}(U,U)\}
 \ge \frac{2J_V(U,U,U,U)}{3G_V(U,U)},\qquad
 \mathbb E q_V(v,T)\le \frac{2G_V(U,\sigma_v)^2}{G_V(U,U)}. \tag{6}
$$
For the first, consider four labels. In the current with sources $1j$, exposing the marked component leaves an exterior vacuum. Replace it by a current with the remaining pair of sources $kl$. Its mass after summing is $G_V(1,j)\mathbb E_{1j} G_{V\setminus T}(k,l)$. It counts exactly the four-source configurations where the component of label 1 contains just labels $1,j$. The three choices of $j$ are disjoint, also for repeated sites. Subtract their sum from the Wick sum and average all labels independently against $U$ to obtain the bound.

For the second, put $H=V\setminus T$. With $T$ fixed let $b$ be the probability that the union of one vacuum in $H$ and one in $V$ fails to connect $v$ to $T$. Then $b^2\le1-q_V(v,T)$. Indeed if $v\notin T$, sum over possible components $B\subset H$ containing $v$. For domains $D,E$ each equal to $H$ or $V$, the probability of a specified such component is $a_B Z_{D\setminus B} Z_{E\setminus B}/(Z_D Z_E)$, where $Z$ is the vacuum partition sum and $a_B$ is the common unnormalized internal mass of connected unions on $B$. This follows by the vacant cut. Cauchy–Schwarz over $B$ gives the inequality since the $H,H$ miss probability equals one. For $v\in T$ it is trivial. Thus $q_V(v,T)\le 2(1-b)$. Condition on the marked component in the single current, whose exterior is a vacuum on $H$, and add a vacuum on $V$. The conditional probability of visiting $v$ is $1-b$. The first identity of [Collision (1)](collision.md) now gives the second claim of (6) upon averaging.

Average (5), use (6) and multiply by $G_V(U,U)$. The result is at most a constant times $A_m G_V(U,U)+\sum_v h(v)^4/B_R$. First exhaust $V$ at fixed $m$, then let $m\to\infty$. This proves (4) without passing a random component to infinite volume.

## 4. Consequences for a conformal subsequence

Suppose the continuum fourth cumulant is nonzero at some distinct tuple. Its negative half is nonnegative everywhere by the meeting interpretation. By translation, dilation and continuity there are four disjoint closed boxes inside $(-1,1)^3$, each with positive volume, on whose product it is at least $c_*>0$. Fix $0<\delta\le1$ and $R=\lfloor\delta r_k\rfloor$. By (C) and homogeneity, the lattice $J$ on the product of the four boxes scaled by $R$ is eventually at least $c_* b_k^{-4}\delta^{-2p}/2$. The volume fractions in $Q_R$ are bounded below independently of $\delta$. Also $A_R\asymp b_k^{-2}\delta^{-p}$ by (3) and (C) on the axis, with uniform constants for each fixed $\delta$ and sufficiently large $k$. Thus $J(U,U,U,U)\ge c' A_R^2$. Equation (4) implies
$$
 B_R\le C R^3 A_R^2 .
$$
At $\delta=1$, convergence on compact annuli implies $\int_{[-1,1]^3}|x|^{-2p}\,dx<\infty$ by monotone convergence of the annuli. Hence $p<3/2$. For general $\delta$, the limsup of $b_k^4 r_k^{-3}B_R$ is at most $C\delta^{3-2p}$, proving (L).

## 5. The other case

If the continuum fourth cumulant vanishes everywhere off diagonals, Wick's formula holds at all separated points. We include the short argument using the [Lee–Yang property as in Newman, pp. 1–2](https://fig.if.usp.br/~marchett/rg/inequalities-ising-models-field-theories-which-obey-lee-yang-theorem_newman.pdf#page=1). For a nonnegative continuous compactly supported $f$ use the linear statistic $X=r_k^{-3} b_k\sum f(i/r_k)\sigma_i$. All its moments converge to the integrated limiting moments. Indeed the first-power bound following (3) and Wick domination suffice by removing near-diagonals as in [Radial §1](radial.md). Use finite free approximants to these moments by diagonal selection through order $k$ with error at most $1/k$. Their fourth cumulants tend to zero.

For any such finite approximant the moment generating function of $X$ is even, entire of exponential type, with zeros only on the imaginary axis by Lee–Yang for nonnegative coefficients. By Hadamard factorization, pairing opposite zeros and normalizing gives $\prod_j(1+z^2/a_j^2)$ over positive imaginary parts with multiplicities. The paired product converges since $\sum a_j^{-2}<\infty$ and evenness kills the linear exponential. Thus the fourth cumulant is $-12\sum a_j^{-4}$, and every higher even cumulant tends to zero because $\sum a_j^{-2n}\le(\sum a_j^{-4})^{n/2}$ for $n\ge2$. Odd cumulants vanish. The moment-cumulant formula gives Wick factorization in the limit. Polarize by using nonnegative linear combinations of finitely many nonnegative tests, then approximate distinct points.

The radial Hilbert space now embeds equivariantly into the symmetric Fock space over the one-spin space. Explicitly send a tuple to the sum over partial pairings within it of the product of those pair correlations times the symmetric tensor of the remaining single-spin vectors. Use the symmetric tensor normalization with inner product given by the permanent. Its Gram formula is exactly Wick's rule for the radial kernel. Dilations intertwine since each internal pair has homogeneity $-2\Delta$. In the one-spin space the Taylor vectors at zero have dimensions $\Delta+n$ and transform as degree $n$ symmetric tensors by the Gram kernel of [Spectral §1](spectrum.md). They span densely because that kernel is real analytic in the ball, hence so is the vector map by local convergent power expansion of its squared norm of differences. Equivalently expand in the radial coordinate along each ray using the convergent generating function $(1-2s\,n\cdot m+s^2)^{-\Delta}$ for $|s|<1$. In any internally odd tensor with signs negative under all three coordinate flips the total degree is at least three, as each coordinate must occur an odd number of times. Its dimension is at least $\Delta+3$. A pseudoscalar has these signs, so the desired projection vanishes in this case too.

For the two negative coordinate reflections the total tensor degree is at least two. With three or more unpaired spins this costs at least $3\Delta+2>\lambda$. With just one spin the only possible term up to $\lambda$ has multi-degree $(1,1,0)$, giving the mixed Taylor vector. Its squared norm is positive by the one-spin kernel. This proves the entire double-reflection projection in the Wick branch. The third component of an axial vector has both negative signs and is orthogonal to the spin-two Taylor vector. Rotations handle the other components.
