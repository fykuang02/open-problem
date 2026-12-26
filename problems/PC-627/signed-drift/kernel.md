# A reversible law for the displacement of the sinks

Use the zero-field model and two-current experiment of [Folding](folding.md), at a fixed subcritical level $s=\chi$. For each $x\ne0$ take roots $0,x$ and denote disconnection by $D$. On $D$ the sinks $u,v$ are distinct. Let $P_x(y)$ be the probability, **conditional on $D$**, that a fair random sign times $v-u$ equals $y$. We use both orientations of every nonzero displacement. In this note $A(x)=\Pr_x(D)$ and $\mathcal A=\sum_iJ_i A(e_i)$.

## 1. The symmetric matrix behind the conditional law

For nonzero $x,y$ define
$$
 H(x,y)=\sum_z\operatorname{Cov}
       (\sigma_0\sigma_x,\sigma_z\sigma_{z+y}).
$$
Then
$$
 \boxed{\quad H(x,y)=2s^2 A(x)P_x(y)=2s^2 A(y)P_y(x).\quad}       \tag{1}
$$
In particular $P$ is reversible with respect to the generally infinite measure $A(x)$. It is positive semidefinite in this weighted space.

Indeed on the disconnected sector of the switched four-source sum, the two pairings give sinks $(z,z+y)$ and $(z+y,z)$. Summing over $z$ gives the two orientations in (1). Even when a sink coincides with a root, the pairing uses a path of length zero. The terms are nonnegative and bounded by $G(z)G(z+y-x)+G(z+y)G(z-x)$ as in [Currents §4](../fixed-ratios/current.md). This gives absolute summability and the free-volume limit. Translation invariance and covariance symmetry give $H(x,y)=H(y,x)$. For finitely supported coefficients $c_x$, the quadratic form of $H$ is the variance per site in the large cube limit of
$$
 \sum_{z\in\Lambda}\sum_x c_x \sigma_z\sigma_{z+x}.
$$
Use the infinite-volume spins, expand the variance and apply dominated convergence to the overlap fractions of the translated cubes. The support is finite and the preceding majorant is summable. This proves positive semidefiniteness. The reversible Markov operator is a contraction by Jensen and invariance, so the result extends by density.

All entries of $H$ are strictly positive. In its $z=0$ term the two pair variables have a common spin. For $x=y$ the contribution is $1-G(x)^2$. Otherwise in the four-source representation take a simple path from $x$ to $y$ that avoids zero. In a free exhaustion prescribe a single first-current copy along it, require no other copies at edges incident to its vertices or to zero, and leave the exterior sourceless. This belongs to the disconnected sector, with zero isolated. Its normalized weight is bounded below by a positive constant depending on the path and couplings. Indeed the remaining two vacuum partition sums divided by the full ones cost at worst the exponential of minus twice the sum of couplings on the finitely many removed bonds, by the normalized spin representation. This proves the claim on $\mathbb Z^3$.

## 2. The local identity that rules out the diagnostic

Define
$$
 L_s(x)=\sum_i \frac{J_i A(e_i)}{\mathcal A} P_{e_i}(x),
 \qquad R_s(x)=\sum_i J_i P_x(e_i).
$$
The first law is exactly the axis mixture from [Matching](../fixed-ratios/matching.md) **after** conditioning on disconnection and symmetrizing the displacement. Differentiating at fixed shape, then using (1), gives
$$
 \boxed{\quad
 \frac{dG_{b_J(s)}(x)}{ds}= L_s(x)
     =\frac{A(x)}{\mathcal A}R_s(x) .\quad}                      \tag{2}
$$
Indeed the inverse-temperature derivative is $\sum_iJ_i H(x,e_i)$, and $d\chi/d\beta=2s^2\mathcal A$. Summability and local uniform domination follow from the same subcritical majorant with a slightly larger inverse temperature. The derivative of the entire correlation row is a probability distribution, with zero at the origin.

For $x=e_i$ alone the diagonal term gives
$$
 2s^2\mathcal A\frac{dG_{b_J(s)}(e_i)}{ds}
       \ge J_i(1-G_{b_J(s)}(e_i)^2)\ge c_J>0.                    \tag{3}
$$
The last bound is finite energy. This excludes the [auxiliary family](diagnostic.md) even at a single label $p>0$. There $s\asymp z^{-2}$ and $G_0(e_i)-G_z(e_i)=O(z^2)=O(s^{-1})$, where $G_0$ denotes the limiting row as $z\downarrow0$. But (3) integrated from $s$ to infinity would make this difference at least $c\,d_p(s)\asymp s^{-1+p/2}$. Thus the family passes the scalar and spatial checks while failing a genuine Ising constraint.

A consequence at every actual shape is
$$
 W_J(M)\le C_J\int_1^\infty f_M(s)L_s(e_i)\,ds .
$$
No corresponding constant lower estimate follows from (3). The omitted factor is the temperature response of a local pair, which need not be bounded by the estimates used here.

## 3. Forward and reverse probabilities on the same segment

For any distinct nonzero $x,y$, (1) gives
$$
 \frac{A(y)}{A(x)}=\frac{P_x(y)}{P_y(x)} .
$$
Take $x=2^l e_i$ and $y=2^h e_i$ with $0\le l<h$. Uniformly over all such choices and $s>1$,
$$
 \sum_{l\le j<h} c_J(j;\log s)
 =\log\frac{P_x(y)}{P_y(x)}
   +\log\frac{1-G(x)}{1-G(y)}
 =\log\frac{P_x(y)}{P_y(x)}+O_J(1).                              \tag{4}
$$
This is exact telescoping with a bounded endpoint adjustment since $1-G(x)$ is uniformly positive off zero. As a result, in the two small-probability tests [Spatial drift (8)](spatial-drift.md) one can replace the entire spatial sum by the difference of the two shapes' log forward-to-reverse ratios, increasing the tolerance by a fixed constant. Neither experiment in such a ratio requires the unconditioned success probability as an input. The displacement events can be rare.

The same observation works for sets. For finite nonempty sets $E,F$ of nonzero displacements put $A(E)=\sum_{x\in E}A(x)$ and
$$
 p(E,F)=\sum_{x\in E}\frac{A(x)}{A(E)}\sum_{y\in F}P_x(y).
$$
This is obtained by choosing the root displacement uniformly in $E$ **before** conditioning on $D$. Then $p(E,F)/p(F,E)=A(F)/A(E)$ by summing (1). For an axial segment $E_l=\{k e_i:2^l\le k<2^{l+1}\}$, monotonicity and doubling give
$$
 A(2^l e_i)\le A(E_l)/|E_l|\le 4 A(2^l e_i).
$$
Consequently the single-point log ratio in (4) can be replaced up to bounded error by
$$
 \log\frac{p(E_l,E_h)}{p(E_h,E_l)}-(h-l)\log2 .
$$
The size term cancels between shapes. One can choose the axis separately at each shape. A multiplicative comparison of the **two directions together** on sufficiently probable level sets would suffice. Reversibility within each shape does not prove this comparison between shapes.

## 4. Summing the reverse probabilities

There is a cancellation that can be proved on **every** high dyadic level interval, without any assumption on the powers. Write
$$
 T_J(s)=\sum_{x\ne0} R_s(x),\qquad
 B_J(s)=\frac{T_J(s)}{\mathcal A_J(\log s)}
        =\sum_{x\ne0}\frac{L_s(x)}{A(x)} .
$$
The last identity is (2). Each $R_s(x)$ uses only a probability conditional on disconnection. We have
$$
 B_J(s)\ge1,\qquad
 \frac1m\int_m^{2m}B_J(s)\,ds\le C_J,\qquad m\ge1.        \tag{5}
$$
In particular, for $J=A,B$ and uniform level sampling on $[m,2m]$,
$$
 \frac1m\int_m^{2m}\left|
 \log\frac{\mathcal A_B(\log s)}{\mathcal A_A(\log s)}
 -\log\frac{T_B(s)}{T_A(s)}
 \right|\,ds=O_{A,B}(1)\quad(m\to\infty).                \tag{6}
$$
Thus replacing the unconditioned probabilities by the total reverse probabilities costs $o(\log m)$ even in mean absolute value under this sampling.

**Proof.** Write $Z(s)=\max_i\xi_i(b_J(s))$, $r(x)=\|x\|_\infty$ and $d_s(x)=\max_i |x_i|/\xi_i(b_J(s))$. By coordinate monotonicity and [Folding (6)](folding.md) on the axis realizing this last maximum,
$$
 A(x)\ge1-\exp[-d_s(x)/2].
$$
Since $e^t-1\ge t$, this gives
$$
 B_J(s)-1\le2\sum_{x\ne0}\frac{L_s(x)}{d_s(x)}
       \le 2Z(s)\sum_{x\ne0}\frac{L_s(x)}{r(x)}.
$$
In particular the sum defining $T_J$ is finite. Integrate the **first** bound on $[m,2m]$. Each $1/d_s(x)$ is increasing in $s$. By (2) and nonnegativity, the excess over $m$ is at most
$$
 2\sum_{x\ne0}\frac{G_{b_J(2m)}(x)}{d_{2m}(x)} .
$$
All quantities in the next estimates are at this same upper endpoint. At sites with at least two nonzero coordinates, choose $i$ minimizing $|x_i|/\xi_i$ among the nonzero ones, breaking ties by index. For fixed transverse coordinates, $d_{2m}(x)$ then equals their maximum rescaled absolute coordinate, say $d>0$. There are at most $2d\xi_i$ admissible nonzero values of $x_i$. Bound each correlation above by setting $x_i=0$, by coordinate reflection. The cost for this choice of $i$ is at most $2\xi_i$ times its central plane sum, hence at most $4m$ by [Planes (2)](../fixed-ratios/planes.md) at large levels. On a single axis the cost is
$$
 2\xi_i\sum_{k\ge1}\frac{G(k e_i)}k\le C_J\xi_i\le C'_J m .
$$
Indeed coordinate monotonicity and the [weak cubic count (6)](../layer-comparison/field-counts.md) imply $G(k e_i)\le C_J k^{-1/3}$, also below the transition by GKS. The length bound follows from the plane inequality and a central plane mass of at least one. This proves (5), with bounded levels handled by $B_J\le1+2Z$. Finally (6) follows from (5) and Jensen applied to the two nonnegative logarithms.

## 5. Where the original weighting still matters

Use $M=2^{n+1}$, $U=\log M$ and let $\omega_M$ be the probability proportional to $ds/(M^2+s^2)$ on $s>1$. View $\pi_{J,U}$ of [Spatial drift](spatial-drift.md) in the same variable $s$. Introduce
$$
 W_J^{\rm rev}=\frac12\int_1^\infty
          \frac{ds}{(M^2+s^2)T_J(s)},\qquad
 E_J=\log\frac{W_J(M)}{W_J^{\rm rev}} .
$$
By (5), $\mathbb E_{\omega_M} B_J\le C_J$. Indeed on $[2^k,2^{k+1}]$ the contribution is at most $C_J 2^{-|k-n-1|}$ after normalization. Therefore
$$
 0\le E_J=-\log\mathbb E_{\pi_{J,U}}(1/B_J)
 \le\mathbb E_{\pi_{J,U}}\log B_J
 \le {\rm KL}(\pi_{J,U}\Vert\omega_M)+\log C_J.             \tag{7}
$$
Here ${\rm KL}$ is relative entropy. For the last inequality apply Jensen to $B_J/(d\pi_{J,U}/d\omega_M)$ under $\pi_{J,U}$. The logarithms are integrable by $1/\mathcal A_J\le C_J\sqrt s$ at large levels and the pointwise bound on $B_J$.

There is also an estimate that requires no entropy assumption. If $E_J\ge cU$ with $c>0$, then
$$
 \pi_{J,U}\{B_J\ge e^{cU/2}\}\ge1-e^{-cU/2},\qquad
 \omega_M\{B_J\ge e^{cU/2}\}\le C_J e^{-cU/2}.               \tag{8}
$$
Apply Markov first to $1/B_J$ and then to $B_J$. For the original sign we have
$$
 2n\log2\,D_n=\log\frac{W_A^{\rm rev}}{W_B^{\rm rev}}+E_A-E_B+O(1).
$$
Consequently, if the reverse widths agree to subpower factors but the original drift fails to vanish, concentration of the form (8) is necessary for at least one shape along a subsequence. The proven cancellation (6) alone cannot justify interchanging the two sampling measures. Neither comparison of the reverse widths nor exclusion of this concentration is proved here.

**An unconditional bound on the loss.** Put $a_U=-\log W_J(M)/U$. Without assuming convergence of $a_U$,
$$
 0\le E_J\le\min\{a_U-1/2,1-a_U\}\,U+O_J(1)
          \le U/4+O_J(1).                                   \tag{9}
$$
Indeed $1/\mathcal A_J\le C_J\sqrt s$ and the same dyadic sum with an extra $\sqrt s$ gives $\mathbb E_{\omega_M}[B_J/\mathcal A_J]\le C_J\sqrt M$. The dyadic majorant still converges since its upper tail is geometric with ratio $2^{-1/2}$. Divide by $\mathbb E_{\omega_M}[1/\mathcal A_J]\asymp M W_J(M)$. By (7), $E_J\le\log\mathbb E_{\pi_{J,U}} B_J$, giving the first bound. For the other, $\mathcal A_J\le\sum_iJ_i$ and Jensen give
$$
 W_J^{\rm rev}\ge \frac{c_J}{M}\mathbb E_{\omega_M}(1/B_J)
        \ge\frac{c'_J}{M} .
$$
Consequently the replacement has cost $o(U)$ if the susceptibility power exists and equals either endpoint $1$ or $2$. At arbitrary shapes the correction to the difference of the two log widths is at most $U/4+O_{A,B}(1)$, since both losses are nonnegative. This is a bound on a change of observable. It is not an unconditional bound of $1/4$ on the difference of inverse exponents.
