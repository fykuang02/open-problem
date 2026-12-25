# The magnetic scaling limit of a weakly nonplanar Ising model

[Physics Commons PC-12299](https://openrsi.foundation/openrsi-physics/commons/p/PC-012299/)

## Statement and precise dependency

Give the spin configuration on $a\mathbb Z^2$ exponent
$$
 \beta_c(\lambda)J\sum_{\langle z,w\rangle}\sigma_z\sigma_w
 +\beta_c(\lambda)\lambda\sum_A V(A)\prod_{z\in A}\sigma_z
 + h a^{15/8}\sum_z\sigma_z .
 \tag{10}
$$
Integer indices denote sites $az$. Bonds and sets are unordered and counted once. Here $J>0$ and the fixed real potential $V$ on nonempty finite sets is translation invariant, invariant under reflections and quarter turns, supported on even sets of bounded diameter, and need not be positive. The inverse temperature is that of the zero-field massless branch specified below. The field is dimensionless.

**Theorem.** For sufficiently small $|\lambda|$ and each fixed $h\ne0$ the infinite-volume Gibbs state exists and is unique at all sufficiently small meshes. In that state, with $M_a(f)=a^{15/8}\sum_z f(az)\sigma_z$, the joint limit for every finite collection of smooth compactly supported test functions is
$$
 \boxed{\quad
 (M_a(f_i))_{i=1}^k\quad\Longrightarrow\quad
 \big(Z_\sigma\,\Phi^{\,Z_\sigma h}(f_i)\big)_{i=1}^k .
 \quad}                                                         \tag{11}
$$
Here $\Phi^t$ is the nearest-neighbor plane magnetic scaling field with the same lattice normalization and $Z_\sigma=Z_\sigma(\lambda)>0$. The same constant multiplies the field observable and the magnetic strength. The limit is random and massive. In the continuum covariance definition of mass its mass is $C_{\rm mass}|Z_\sigma h|^{8/15}$ with the nearest-neighbor constant. The fields converge also as random distributions, and the moments of the displayed vectors converge.

**Outside input.** The critical trajectory and its one-spin linearization are taken from the OpenAI preprint [Conformal universality of bulk Ising correlations under weak interactions, September 2026](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf) (referred to as BU below). We rely on its Proposition 6.2 and Proposition 7.1 in Section 7.2 (equation (7.4)). We state the mathematical input explicitly in (12)–(13). Theorem 1.1 there gives the critical interpretation via massless zero-field correlations. These are research preprint results, subject to the [authors' caveat](https://github.com/openai/math/blob/main/README.md). We have not independently proved the radial estimates underlying them. Thus the interacting conclusion depends on those inputs. No global uniqueness of the zero-field transition temperature for signed interactions is assumed or claimed. All uniqueness statements here concern the weak **nonzero** magnetic field.

A finite collection of separated correlation limits by itself would not justify either tilting the infinite plane or summing over collisions. The proof below treats the uniform field in a local norm and a change of field in a second, summable norm. At a small fixed physical radius, a whole-square conditional comparison with the ordinary magnetic model becomes possible. In particular no ferromagnetic inequality is applied to the signed perturbation.

## 1. Zero-field input and a single field insertion

Use [the local map, bounds (1)–(8) and infinite-volume identity (9)](local.md). A carrier is connected and contains its anchor. $B_r$ denotes the weighted norm rooted at a radius-$r$ block, and $A_r$ the total norm with weight $e^{n_r(A)}$. We use $B_r(z)$ for the square itself when its argument is a site. Split the interaction into a zero-field background and changes of field. At a nonlinear output involving field entries, keep only field anchors in the averaging of anchor choices. This convention matters. A derivative in one field entry has its original anchor, as in the marked construction in BU.

Write $K_c=\frac12\log(1+\sqrt2)$. The background at the microscopic level relative to the critical nearest-neighbor law consists of the first two terms of (10), with $K_c$ subtracted from each bond coefficient. As in BU, split the thermal bond equally between its two endpoint anchors with the two-site carrier. Use the fixed symmetric connected-carrier convention for the other terms in that paper. All magnetic changes are initially one-site entries. Put $r_j=r_0 b^j$ with a sufficiently large fixed integer $b$ (BU's block ratio $L$), then a sufficiently large fixed integer $r_0$. Apply one preliminary map to $r_0$ and the maps of [local.md](local.md) thereafter.

The input from BU is as follows.

1. For the real analytic branch $\beta_c(0)=K_c/J$ of Proposition 6.2 the zero-field nonscalar lists obey
$$
 h_{j+1}=\mathcal R_j(h_j),\qquad B_{r_j}(h_j)\le C|\lambda|\gamma^j,
 \qquad 0<\gamma<1.                                              \tag{12}
$$
2. Differentiate the plane lists of nonscalar coefficients at zero magnetic field in the coefficient of $\sigma_z$ in the microscopic exponent. Denote the resulting list by $D_{j,z}$. It is supported on carriers containing $z$ and anchored there. With $P_{r,z}$ denoting critical nearest-neighbor conditional averaging at zero field on the square cut, the one-source limit of BU, Section 7.2, gives
$$
 r_j^{1/8}D_{j,z}
   = Z_\sigma\, r_j^{1/8} P_{r_j,z}\sigma_z + \eta_{j,z},
 \qquad A_{r_j}(\eta_{j,z})\longrightarrow0.                     \tag{13}
$$
The displayed main term is one entry on $B_{r_j}(z)$. This is BU's distinguished spin list. Indeed multiplying the microscopic derivative by $r_j^{1/8}$ implements their normalization by $r_0^{1/8}$ and the factor $b^{1/8}$ at each derivative. The per-step derivative is exactly their marked derivative since background maps agree and the unique field occurrence supplies the anchor. All scalar derivatives vanish by spin inversion. Translation covariance makes the error norm independent of $z$. The amplitude is real analytic near zero, $Z_\sigma(0)=1$, hence positive on a smaller interval.

These are the only interacting estimates imported. We use the freedom in BU to take $b$ sufficiently large before fixing $r_0$ and decreasing the coupling threshold. For (13) we need only convergence. Its left side is uniformly bounded in total norm by (13) and the uniform spin bound (N4) in [nearest.md](nearest.md).

## 2. Summing the one-spin response

A strengthened fact follows from (13) and the one-step bounds. With $A_r^{(p)}$ denoting the total norm with weight $e^{p n_r(A)}$, both terms on the right of (13) are bounded uniformly in $A_{r_j}^{(2)}$. For the derivative on the left this follows by applying the doubled-weight tree estimate of [local.md](local.md) at the last step to the previous bounded normalized derivative, paying the fixed factor $b^{1/8}$. The preliminary derivative is bounded by the finite-shape estimate. The one-square entry is bounded by (N4). Cauchy–Schwarz then gives $A_{r_j}^{(3/2)}(\eta_{j,z})=o(1)$.

Write $p=15/8$, $d_j=ar_j$ and for a bounded complex profile $g$ define the linear-response list
$$
 L_j(g)=a^p\sum_z g(az)D_{j,z}.
$$
For translates of a carrier $A$, the number hitting a specified $r$-square equals $|A+B_r|=r^2 n_r(A)$. The extra weight above absorbs $n_r(A)$. If $f$ is bounded and supported in a fixed compact set then $\sum_z |f(az)|\le C_f a^{-2}$ for small $a$. Consequently
$$
 B_{r_j}(L_j(g))\le C_g d_j^{15/8},\qquad
 A_{r_j}(L_j(f))\le C_f d_j^{-1/8}.                             \tag{14}
$$
In these estimates replacing the derivative by its error term $r_j^{-1/8}\eta_{j,z}$ gains a factor tending to zero as $j\to\infty$. The main term as a function is the sum of the local entries
$$
 Z_\sigma a^{15/8}g(az)P_{r_j,z}\sigma_z .
$$
For compactly supported $g$ its sum is written $Z_\sigma\widehat M_a(g)$ at the final scale. For constant $g$ it is used only as an interaction.

## 3. Nonlinear estimates for a finite field

Let $U_j(g)$ be the nonscalar field list when the microscopic profile is $a^p g(az)$. Together with $h_j$ these are the actual two-color output. Let $Q_j(g)=U_j(g)-L_j(g)$. Compare $g_0=h$ and $g_1=h+f$, with $f$ complex, bounded and of fixed compact support. All constants here are uniform over bounded sup norms on that support. The following estimates hold down to the last scale $k$ with $r_k\le\delta/a$, for sufficiently small fixed $\delta>0$,
$$
 \begin{aligned}
 B_{r_j}(Q_j(g_i))&\le C d_j^{15/4},\\
 A_{r_j}(Q_j(g_1)-Q_j(g_0))&\le C d_j^{7/4},\\
 \sum_{l=-1}^{j-1}\big|c_l(g_1,g_0)\big|&\le C d_j^{7/4}.
 \end{aligned}                                                   \tag{15}
$$
Here $c_l$ is the **total change** in the scalar increment at the step into scale $l+1$, with $l=-1$ the preliminary step. No infinite scalar is subtracted from another. The changes are summed as absolutely summable lists.

For the preliminary step the rooted input change is $O(a^p)$ and the total local difference $O(a^{p-2})$. Taylor's estimate (8) gives orders $a^{2p}$ and $a^{2p-2}$, and the same latter bound for the scalar difference since the linear scalar is zero. These are (15) with fixed $r_0$. At later steps put $B_j^*=\max_i B_{r_j}(Q_j(g_i))$ and $A_j^*=A_{r_j}(Q_j(g_1)-Q_j(g_0))$. Let $K$ be independent of sufficiently large $b$. By (6), (7), (12), after decreasing the permitted $|\lambda|$ depending on $b$, the derivative of the joint nonscalar and scalar map at $h_j$ is bounded by $K b^2$ in rooted norm and by $K$ in total norm. This holds on field changes. The first-order coefficients are already counted in $L_{j+1}$, with zero scalar. In particular $D\mathcal R_j(h_j)L_j(g)=L_{j+1}(g)$ holds coefficientwise even for the constant profile. With one field occurrence, the output has its original anchor $z$, so $g(az)$ factors out for each output index. No approximation in rooted norm by compactly supported profiles is used. Applying (8) to the remaining terms gives
$$
 \begin{split}
 B_{j+1}^*&\le K b^2 B_j^*+C_b(d_j^p+B_j^*)^2,\\
 A_{j+1}^*+|c_j(g_1,g_0)|&\le K A_j^*
       + C_b(d_j^p+B_j^*)(d_j^{p-2}+A_j^*).
 \end{split}                                                     \tag{16}
$$
The second estimate roots at an occurrence of the change between the two fields, so it remains valid even though the constant field has infinite total norm.

Choose $b$ so large that $K b^2<b^{2p}/2$ and $K<b^{2p-2}/2$. For clarity, start the induction with bounds $B_j^*\le D d_j^{2p}$ and $A_j^*\le D d_j^{2p-2}$. For $D\delta^p\le1$ the two nonlinear terms in (16) are bounded by $4 C_b d_j^{2p}$ and $4 C_b d_j^{2p-2}$. First choose $D$ large enough for these terms and the preliminary step, then take $\delta$ small enough for the induction and the analytic balls. This proves the first two bounds and bounds each scalar change by $C d_{j+1}^{7/4}$. Summing the geometric series proves (15). The allowed interaction strength is fixed before the test function or the physical box size is chosen.

## 4. Transfer to a Gibbs state and conditional comparison

At every mesh there is at least one Gibbs state for (10) by compactness and finite range. Start with any such state $\mu_a$. Apply (9) to the real background with profile $h$ and the complex change $i f$, now taking $f$ real. Its hypotheses hold at every step by (12)–(16). There are finitely many steps for each mesh. Put $r=r_k$ and $d=d_k\in[\delta/b,\delta]$. By (13)–(15) the final real state $\widetilde\mu_a$ has exactly the form (U1) of [uniqueness.md](uniqueness.md), with $h'=Z_\sigma h$. In detail the error list is the sum of $h_k$, the linear error for the constant field and the nonlinear remainder. Their rooted norms are respectively $O(|\lambda|\gamma^k)$, $o_{k\to\infty}(1)d^p$ and $O(d^{15/4})$. The first two vanish at fixed $\delta$ as $a\downarrow0$.

The change in the last exponent is $i Z_\sigma\widehat M_a(f)$ up to a uniform sup error $C_f d^{7/4}+o_{a\downarrow0;\delta,f}(1)$. Here the linear total error is $o_{k\to\infty}(1)d^{-1/8}$ and the remaining error uses (15). The scalar sum obeys the same sufficient bound. Because the leading change is purely imaginary, (9) yields
$$
 \left|\mu_a(e^{i M_a(f)})
   -\widetilde\mu_a(e^{i Z_\sigma\widehat M_a(f)})\right|
 \le C_f d^{7/4}+o_{a\downarrow0;\delta,f}(1).                   \tag{17}
$$
This uses no reweighting by an infinite sum in the plane.

For a fixed physical square $Q_L$, cover it by $O_L(d^{-2})$ root blocks. The terms of the error list meeting it thus have total sup norm $O_L(d^{7/4})+o_{a\downarrow0;\delta,L}(1)$. This gives exactly (N1) in [nearest.md](nearest.md), with the auxiliary sequence there constantly equal to $\widetilde\mu_a$. The comparison (N2) controls the **entire conditional distribution** in the square, uniformly over the exterior, by the nearest-neighbor law with field $h'a^{15/8}$. This has two uses.

* For fixed $h'\ne0$, choose one sufficiently small $\delta$ as in [the block coupling](uniqueness.md). It proves uniqueness of the transformed state and then of $\mu_a$ for every sufficiently small $a$. Thus taking the thermodynamic limit first has a unique meaning. The distributional comparison itself would hold for every Gibbs choice.
* Apply the observable comparison (N6) and the exterior estimate (N7)–(N8) in [nearest.md](nearest.md). For each fixed large $L$, send $a$ to zero in upper limit with $\delta$ fixed, then $\delta$ to zero. The remaining exterior error tends to zero as $L\to\infty$. Together with (17) this gives the same limiting characteristic function as in the nearest-neighbor plane at field $h'$ evaluated on $Z_\sigma f$. The plane limit, its mass and joint convergence are identified in Section 5 of that note. The proof does not take a continuum limit in a box before selecting the original thermodynamic state.

## 5. Tightness and moments

There is also a useful uniform-integrability consequence. For tests in a fixed compact set with sup norm at most one, choose a single sufficiently small $\delta$ in (15) for both real perturbations $f$ and $-f$. At this fixed $\delta$ the **entire** last change has total norm at most $C(d^{-1/8}+d^{7/4})$ by (14)–(15), uniformly for small mesh. Applying (9) with the real changes gives
$$
 \sup_{a\ \mathrm{small},\, f}\ \mu_a\big(e^{|M_a(f)|}\big)<\infty.
$$
Rescaling a fixed test and using Hölder for a finite collection proves convergence of all joint moments from convergence in law. In particular the second moments are uniformly bounded for tests in the stated class.

For a smooth compactly supported cutoff, multiply the random distribution by it and view the result in a larger periodic square. The real and imaginary parts of all its Fourier coefficients have bounded second moments uniformly in the frequency and mesh by the preceding estimate. Consequently its expected squared $H^{-s}$ norm is bounded for every $s>1$, by summing the Fourier weights in dimension two. Compact embedding into $H^{-s'}$ for $s'>s$ gives tightness. Exhaust the plane by a countable sequence of cutoffs equal to one on successively larger squares. A diagonal subsequence has consistent local limits, identified by (11). This proves convergence in $H^{-s'}_{\rm loc}$ for each $s'>1$, in particular as random distributions.

## 6. Equation of state and the zero-field endpoint

Here are two consequences. Let $H$ denote the dimensionless per-site field on the lattice of unit mesh, with the interactions in (10) held fixed. Let $m_\lambda(H)$ be the mean spin in its unique state at small $H\ne0$ and $p_\lambda(H)$ the infinite-volume log partition function per site. With the constant $B$ from the nearest-neighbor pressure limit in Section 4 of [nearest.md](nearest.md),
$$
 \begin{aligned}
 m_\lambda(H)&\sim \tfrac{16}{15} B\, Z_\sigma^{16/15}
                   \operatorname{sign}(H)|H|^{1/15},\\
 p_\lambda(H)-p_\lambda(0)&\sim B\, Z_\sigma^{16/15}|H|^{16/15}
 \qquad(H\to0).
 \end{aligned}                                                   \tag{18}
$$
Indeed the nearest-neighbor plane expectation of $\sigma_0$ at local field $t a^{15/8}$, multiplied by $a^{-1/8}$, tends to $(16/15)B\operatorname{sign}(t)|t|^{1/15}$. To see this, sandwich the plane average over a square between the two extremal boundary averages. Divide the corresponding expectations of $M_a(Q_S)$ by $S^2$. The convex difference-quotient argument of (N7) gives this derivative for both bounds in the successive limits. The plane expression equals $a^{-1/8}$ times the spin expectation times a factor tending to one by translation invariance. The same argument, or a uniform exponential moment bound using (N3) and a fixed enclosing square tilted by $tM_a$, identifies the mean of $\Phi^t(f)$ as the derivative times $\int f$.

For $H>0$ take $a=H^{8/15}$ and $h=1$. The translation-invariant original expectation of $M_a(f)$ for $\int f=1$ is $a^{-1/8}m_\lambda(H)(1+o(1))$. Equation (11) and moment convergence give the first line of (18) including the extra factor $Z_\sigma$ from the spin itself. Spin reversal gives the other sign. For the second line integrate the finite periodic-volume mean spin from zero to $H$ and use dominated convergence. Pointwise convergence for each sufficiently small nonzero intermediate field follows from uniqueness, and the means have modulus at most one. The thermodynamic pressure exists by the finite-range surface bound (tiling into squares changes the log by at most the sum of the norms of the crossing terms).

At $h=0$, (12)–(17) and the fixed-square and pressure comparisons still hold. The derivative of $B|t|^{16/15}$ at zero is zero, so (N7)–(N8) apply. Using the [critical nearest-neighbor field limit of Camia, Garban and Newman](https://arxiv.org/pdf/1205.6610), the limit is $Z_\sigma\Phi^0$ for **any choice** of a zero-field Gibbs state at each mesh. The magnetic uniqueness argument is not needed for this endpoint.
