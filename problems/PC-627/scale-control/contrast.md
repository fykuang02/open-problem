# Splitting two equal couplings when the third coupling is arbitrary

Work in the zero-field nearest-neighbour ferromagnet on $\mathbb Z^3$ with log weight $\sum_{x,i}K_i\sigma_x\sigma_{x+e_i}$, spins $\pm1$, and the free state. Take
$$
 K=(a,a,c),\quad a,c>0,\qquad
 E_i(x)=\tfrac12\sigma_x(\sigma_{x+e_i}+\sigma_{x-e_i}),\quad D=E_1-E_2 .
$$
$D$ is centered by exchange symmetry. Let $U(h,n)=\langle D(0)D(h_1,h_2,n)\rangle$ and $r=|h|_\infty$. Constants below are uniform on compact positive sets of couplings, on the disordered side up to and including the critical surface. Write $\ell(x)=\log(2+x)$.

**Result.** For $R\ge2$,
$$
 \sum_{\max(r,|n|)>R}|U(h,n)|\le C R^{-1/2}\ell(R)^2,\qquad
 2\operatorname{sech}^4(4a+2c)\le H(K):=\sum_{h,n}U(h,n)\le C . \tag{1}
$$
Below criticality $H$ is the second derivative at zero of the pressure per site at $(a+t,a-t,c)$. At the transition it is the limit from the disordered side. At any fixed critical $K_*$ of this form and nearby disordered or critical $K$ of the same form, with $\delta=\|K-K_*\|_\infty>0$,
$$
 |H(K)-H(K_*)|\le C_*\,\delta^{1/8}\sqrt{\ell(1/\delta)} . \tag{2}
$$
In particular (2) compares responses at distinct critical ratios $c/a$. The split direction is an eigenvector of the subcritical pressure Hessian, by symmetry, with eigenvalue $H/2$. No differentiability of the pressure at criticality in this direction is assumed or inferred.

**Relation to existing work.** This extends one part of [Jinchen He (Greyyy-HJC), submission #13269, §§1–3](https://github.com/Greyyy-HJC/ising-3d/blob/de23f3ca2b1cf73fba112132325b00977650e82d/B6-critical/proof.md). That argument gives stronger spatial decay and a surface error at *three* equal couplings. We use its reflection signs, transfer gradient and smoothing argument in two dimensions. Exchanging the third coordinate with the first would now change the law. Instead we bound each vertical Fourier slice by two successive diagonal line averages, then recover an absolute vertical tail by counting sign changes of polynomial approximations. Only the split of the equal pair is controlled. Changing $c/a$ moves in a different direction.

The reflection argument for the off-diagonal shear in
[#8668](https://github.com/OpenRSI-Foundation/physics-commons/issues/8668)
and [#13265](https://github.com/OpenRSI-Foundation/physics-commons/issues/13265)
has the opposite horizontal mirror signs. Here $D$ is even across
each axis and odd across each diagonal, as in #13269.

## 1. Slices and the diagonal line bound

First take a subcritical vector. Write $G(x)=\langle\sigma_0\sigma_x\rangle$. Exponential decay and the infrared bound $0\le\widehat G(p)\le C/|p|^2$ are used in the form of [Planes §§2,5](../fixed-ratios/planes.md) and [Thermal §1](../fixed-ratios/thermal.md). Integrals on tori are normalized. We need
$$
 |U(h,n)|\le C G(ne_3)^2\le C\ell(|n|)^2/(1+|n|)^2 .                 \tag{3}
$$
Indeed the covariance of two bonds is nonnegative and at most the sum of the two cross-pair products by GKS and the Lebowitz inequality, including coincident labels. For instance in the switching proof in [Regularity §1](../layer-comparison/regularity.md) one may just drop the disjointness restriction on each matching at zero field. Each cross pair is at most $G(ne_3)$ by reflection Cauchy–Schwarz at the midway height. The axial sequence is nonnegative and nonincreasing by reflection log convexity and boundedness. For $N\ge2$, the Fejér kernel $F_{2N}(t)=|\sum_{j=0}^{2N-1}e^{ijt}|^2/(2N)$ therefore gives
$$
 N G(Ne_3)\le\int F_{2N}(p_3)\widehat G(p)\,dp
 \le C\int F_{2N}(t)\log(2+\pi/|t|)\,dt\le C\ell(N).
$$
The middle estimate integrates over two momenta. For the last one split at $1/N$, using $F_{2N}\le 2N$ inside and unit integral outside.

Set
$$
 V(h)=\sum_n U(h,n)e^{iqn},\qquad S(k)=\sum_h V(h)e^{ik\cdot h} .
$$
The suppressed $q$ is arbitrary. The sums are absolutely convergent by subcritical decay. $V$ is real, invariant under horizontal sign flips and interchange, and uniformly bounded by (3). $S\ge0$ by positivity of the covariance. We prove
$$
 \sup_k S(k)\le25 V(0),\qquad
 |S(k)-S(0)|\le C V(0)|k|^2 .                                      \tag{4}
$$

For a horizontal signed axis or diagonal $v$ (entries $0,\pm1$), put $d=|v|^2$ and let $\theta_b$ reflect in $x\cdot v=b$. The sign $\epsilon$ of $D$ under the linear reflection is $+1$ for axes and $-1$ for diagonals. For $b=0,-d/2$ we have
$$
 [\epsilon V(x-\theta_b y)]_{x\cdot v,y\cdot v\ge1}\succeq0.       \tag{5}
$$
The observable extends only one unit in the projection $x\cdot v$, even for diagonals. These mirrors preserve the couplings. At site mirrors condition on the separating spins, and at bond mirrors expand each crossing factor as $\cosh a(1+\tanh a\,\sigma_x\sigma_{\theta_b x})$ to obtain reflection positivity in symmetric free boxes. Pass first to the free limit, then use observables summed over $M$ consecutive heights with coefficients $e^{iqn}/\sqrt M$. Their difference multiplicities tend to one after normalization, giving (5) by (3).

For $\eta\perp v$, set $h_j=\sum_{x\cdot v=j} V(x)e^{i\eta\cdot x}$. These numbers are real and even by the two perpendicular mirror symmetries. Thus $f(t)=S(\eta+tv)=h_0+2\sum_{j\ge1}h_j\cos jt$ has $|h_j|\le h_0$ since $f\ge0$. Testing (5) by plane waves on layers gives $h_j\ge0$ for $j\ge2$ on axes, and $[-h_{j+l}]_{j,l\ge1}\succeq0$ on diagonals. Indeed the axis mirrors give separations $2j,2j+1$, and the site diagonal through the origin gives $j+l$. On each layer take $M$ consecutive sites along the primitive tangent, starting from a fixed representative of the layer, and normalize by $\sqrt M$. Every allowed difference has limiting weight one. This also accounts for the parity offset between adjacent diagonal layers.

On a diagonal put $b_j=-h_j$. Then $b_{2j}\ge0$ for $j\ge1$, and $|b_{2j+1}|\le (b_{2j}+b_{2j+2})/2$ for $j\ge1$. Since $f(0)+f(\pi)\ge0$, the sum of positive-index even $b_j$ is at most $h_0/2$. Consequently
$$
 \sup_t f(t)\le 5 h_0=5\int f(t)\,dt .
$$
Apply this first on one diagonal through $k$ and then on the other through each integration point. The map $(s,t)\mapsto (s+t,s-t)$ preserves normalized Haar measure by surjectivity, so the double average is $V(0)$. This proves the first assertion of (4).

On an axis $f(t)-f(0)\le h_0 t^2$ by the signs beyond the first mode. On a diagonal put $w_j=1-\cos jt$. Then
$$
 \sum_{j\ge2} b_j w_j\ge
 \sum_{j\ge2,\ j\ {\rm even}} b_j\big[w_j-(w_{j-1}+w_{j+1})/2\big]
 \ge -\tfrac12 t^2\sum_{j\ge2,\ j\ {\rm even}}b_j .
$$
Here an extra nonpositive term at $j=2$ is harmless. Including the first mode yields $f(t)-f(0)\ge-C h_0t^2$. Apply the upper estimate in the two axis components of $k$ and the lower estimate in its two orthogonal diagonal components, in each case using $h_0\le25V(0)$. This proves (4).

## 2. Horizontal localization, uniformly in vertical frequency

We give details of the two-dimensional version of the transfer argument of [#13269, §2](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269). We claim
$$
 |V(h)|\le C(1+r)^{-4}.                                             \tag{6}
$$
For a chosen $v$, use the first matrix (5) at $b=0$ as the Gram matrix for vectors $u_x$. The shift $T u_x=u_{x+v}$ is symmetric, and positive by the matrix at $b=-d/2$. For every finite linear combination $w$, all $\|T^m w\|$ are bounded by (3) times a constant depending on its coefficients. Iterating $\|T^m w\|^2\le\|w\|\|T^{2m} w\|$ gives contractivity, including preservation of the null space. Thus $0\le T\le I$ after quotient and completion.

For $r\ge2$ the numbers $M_r=V(r e_1)$ are moments of order $r-2$ of the axis transfer at $u_{e_1}$, hence nonnegative and nonincreasing. For $h\cdot v=r$ along a maximizing signed axis, Cauchy–Schwarz for $T^{r-2}$ on $u_{h-(r-1)v},u_v$ gives $|V(h)|\le M_r$ by the horizontal symmetries.

An edge of the horizontal lattice with smaller endpoint radius $r\ge40$ satisfies
$$
 |V(x)-V(y)|\le (C/r)M_{\lfloor r/5\rfloor}.                        \tag{7}
$$
In fact if $m=x\cdot v\ge40$, choose a signed axis $e$ with $e\cdot v=1$, $z=\lceil m/2\rceil e$, $y'=x+\theta_0 z$ and $k=\lfloor\lfloor m/2\rfloor/(2d)\rfloor$. The difference $\epsilon[V(x+v)-V(x)]$ is the matrix element of $T^{2k}(T-I)$ between $u_{y'-kv}$ and $u_{z-kv}$. Their projections are at least $m/5$, so their reflected separations in maximum norm are at least $m/5$ and their squared norms at most $M_{\lfloor m/5\rfloor}$. Use $\sup_{0\le t\le1}t^{2k}(1-t)\le1/(2k+1)\le C/m$. For a step increasing the absolute value of a nonmaximal coordinate, add the outward maximal axis to form a diagonal step, then subtract the maximal-axis difference starting at the endpoint. This proves (7).

Write $p_L$ for the law of the sum of two uniforms on $\{0,\ldots,L-1\}$ minus two more, all independent. Its transform $P_L=|L^{-1}\sum_{j=0}^{L-1}e^{ijt}|^4$ satisfies
$$
 c/L\le\int P_L=p_L(0)\le1/L,\qquad \int t^2P_L(t)\,dt\le C/L^3 .
$$
The lower bound follows on $|t|\le1/L$, and the upper bounds by Parseval for the squared modulus and the geometric sum bound $\pi/(L|t|)$. For $R>2L$ the constant $S(0)$ contributes zero in Fourier inversion at $Re_1$ after multiplication by $P_L(k_1)P_L(k_2)$. Thus by (4)
$$
 |(p_L^{\otimes2}*V)(Re_1)|\le C L^{-4} .
$$
Take a record $R$ for $r^4 M_r$ on $2\le r\le R$, and $L=\lfloor R/B\rfloor$ for a sufficiently large fixed $B$, $R\ge 2B$. Every point of the average is within $4L$ steps of $Re_1$ at radius at least $R/2$ along a shortest path. By (7) the average differs from $M_R$ by at most
$C(L/R)M_{\lfloor R/10\rfloor}\le C' M_R/B$.
Choose $B$ so this is at most $M_R/2$. Smaller records are bounded using (3). This proves (6) with constants independent of $q$.

## 3. Absolute summation in the long direction

The Fourier bound (6) alone would lose a factor $\sqrt N$ under a direct Cauchy–Schwarz estimate in a height interval of length $N$. A second use of reflection positivity reduces this loss to logarithms.

For fixed $h$, the vertical sequence has a representation
$$
 U(h,n)=\int_{[0,1]} t^{|n|}\,d\lambda_h(t),\qquad
 \|\lambda_h\|_{\rm TV}\le4 .
$$
Indeed use the same shift construction vertically with $D$ at heights $\ge0$, since its support is contained in one layer. The two vectors at height zero are translates of $D$, of norm at most two. Spectral projections between them give this real signed measure by Cauchy–Schwarz on partitions. For $\Re z>0$ the integral of $t^z$ (zero at $t=0$) is analytic and bounded by four. On $[N,2N]$, Taylor expansion at $3N/2$ on the circle of radius $N$ gives a real polynomial of degree $m$ with uniform error at most $4\cdot2^{-m}$. Choose $m=\lceil\log_2(4N(1+r)^4)\rceil$.

For any subinterval $I$ of the integers in $[N,2N)$, Fourier inversion in $q$ and (6) imply
$$
 \left|\sum_{n\in I}U(h,n)\right|\le C(1+r)^{-4}\ell(N).
$$
Indeed the interval sum of exponentials is bounded by $\min(N,\pi/|q|)$. Split the octave into at most $m+1$ intervals of constant polynomial sign, assigning integer zeros to adjacent intervals (the identically zero case uses the approximation error alone). On each, the sum of absolute values is at most the absolute signed sum plus twice the sum of approximation errors. Thus
$$
 \sum_{N\le n<2N}|U(h,n)|
 \le C(1+r)^{-4}\ell(N)\big[\ell(N)+\ell(r)\big].                 \tag{8}
$$
For $r\le N^{1/4}$ instead sum (3) at cost $C N^{-1/2}\ell(N)^2$ over that whole part of the octave. For $r>N^{1/4}$ sum (8) using $8r$ sites at radius $r$, at the same cost. Summing dyadically proves the claimed tail in height, using vertical reflection for negative $n$. For $r>R$ and $|n|\le R$, Parseval in $q$ and (6) give a total at most $C\sqrt R\sum_{r>R}r^{-3}\le C R^{-3/2}$. This finishes the tail estimate. At a critical coupling approach along the ray from below. Fixed free spin monomials converge by GKS and finite-box continuity (take the supremum over free boxes). Fatou transfers the absolute tail, so the full sum also converges along this approach.

## 4. The response and its dependence on shape

For the pressure identity below criticality one may use finite free boxes and differentiate twice. Here are the limit details. A small closed neighborhood of the subcritical couplings is dominated by a slightly larger subcritical multiple of the same vector. The latter gives a summable bound on every bond covariance by the cross-pair estimate in §1. For each fixed displacement the spatial averages converge by the free limit, comparing interior even monomials between smaller centered boxes and the full lattice, with a negligible boundary fraction. Hence the finite pressure Hessians converge pointwise, with uniform bounds. Their limit is continuous there. Indeed fixed even monomials are continuous by uniqueness in the subcritical region (any weak limit is Gibbs), and summable domination handles the displacement sum. Integrate twice along the split direction to obtain the claimed derivative. Moving from forward bonds to the two half-bonds defining $E_i$ only translates the summation indices.

For the lower bound in (1), the variance of $\sum_{x\in Q}D(x)$ divided by the volume of a growing cube $Q$ tends to $H$ by absolute summability. Given all even spins the odd spins are independent, of conditional variance at least $v=\operatorname{sech}^2(4a+2c)$. The coefficient of each interior odd spin is the sum of its two first-axis neighbors minus the sum of its two second-axis neighbors. Its expected square is at least $4v$ by conditioning instead on the odd spins. The odd fraction tends to $1/2$, proving $H\ge 2v^2$. This conditioning argument is also used in [#13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269).

There is a sharper approximation to the **signed** sum than truncating (1). Let $w_L(h)=p_L(h_1)p_L(h_2)/p_L(0)^2$, a weight between zero and one by Fourier positivity. For all $L,N\ge2$,
$$
 \left|H(K)-\sum_{|n|\le N,h} w_L(h) U(h,n)\right|
 \le C\left(L^{-2}+\frac{L^2\ell(N)^2}{N}\right).                  \tag{9}
$$
At $q=0$, (4) integrated against the normalized $P_L(k_1)P_L(k_2)$ gives the first term by the second moment estimate. The height truncation costs the second term by (3) and $\sum_h w_L(h)\le C L^2$. The critical version follows by the limits above.

For any fixed critical $K_*$, the [pair regularity bound (1)](../layer-comparison/regularity.md) controls all spin pairs by $C_*\sqrt\delta$ between $K_*$ and any coupling vector within distance $\delta$. To see the same estimate for four spins, sandwich the two vectors between their coordinatewise minimum and maximum. Use the free zero-field random-cluster coupling with cluster weight two and bond probabilities $1-e^{-2K_i}$. In finite boxes the laws are stochastically ordered since a conditional open probability is either $p$ or $p/(2-p)$ according as the endpoints are already connected or not. Coloring each cluster by an independent uniform sign gives the Ising law by expanding the bond weights. A spin monomial is thus the probability that every cluster contains an even number of its marked labels. This event is increasing and can change only if one of at most six pair connections changes. In an ordered coupling each such probability of change is the difference of the corresponding two-point functions. Pass the finite inequalities to the free limits before applying pair regularity. This proves $\sup_{h,n}|U_K(h,n)-U_{K_*}(h,n)|\le C_*\sqrt\delta$ by expansion of $D$.

Apply (9) twice. The retained sum costs at most $C_*L^2 N\sqrt\delta$ in the comparison. With $B=\ell(1/\delta)$ choose $N\asymp \delta^{-1/4}B$ and $L^2\asymp\delta^{-1/8}B^{-1/2}$, rounding to integers. The three errors give (2). For critical shapes parametrized by $J=(1,1,\rho)$, $\rho>0$, the function $\beta_c(J)$ is locally Lipschitz by comparison between proportional rays $(1\pm C|\Delta\rho|)J$. Thus one may also take $\delta$ of order $|\Delta\rho|$ in the critical comparison.

The estimate concerns the linear response in the direction $(1,-1,0)$. It supplies no bound on the thermal eigenvalue or on the inverse susceptibility width in the direction $(1,1,\rho)$.
