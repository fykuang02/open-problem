# Fluctuations under an exact rare magnetization

This result needs only the spatial estimates (S) from the [lattice proof](README.md). It does not use the existence of a unique critical scaling field, regular variation, or identification of a pressure amplitude.

## Theorem

Work in the plane or volume window $D_R$ of that proof. Let $k$ be an allowed positive magnetization with
$$
 k/s_R\longrightarrow\infty,\qquad k/R^d\longrightarrow0 .
$$
Take the unique tilt $h>0$ with $E_h M_R=k$, and put $v=\operatorname{Var}_h M_R$. Write $x'$ for the first $d$ coordinates of $x$. Under **exact conditioning** on $M_R=k$ the random distributions
$$
 Z_R=\frac1{\sqrt v}\sum_{x\in D_R}
 \big(\sigma_x-E_h\sigma_x\big)\delta_{x'/R}
$$
converge in $H^{-s}(\mathbb T^d)$, for every $s>d/2$, to white noise with its constant mode removed. In particular for real smooth periodic tests,
$$
 \lim \operatorname{Cov}(Z_R(f),Z_R(g)\mid M_R=k)
 =\int fg-\int f\int g . \tag{12}
$$
Lebesgue measure on the unit torus has mass one. The use of the torus specifies the test space, leaving the original lattice interaction unchanged. The centering is the exact spatial mean profile in the tilted state. Replacing each center by $k/R^d$ would require a separate bound near the boundary. The conclusion holds also for negative targets by spin flip.

## 1. Pressure comparison implies a diagonal covariance

Use the scale $r$ and $V=(R/r)^d$ chosen in §2 of the lattice proof, so $A\le h s_r\le B$, $r\to\infty$, $V\to\infty$, $v\asymp V s_r^2$. For any fixed integer $n\ge2$, partition $(0,1]^d$ into $m=n^d$ equal half-open cubes. Assign sites by their scaled locations. Write $M_j$ for the sums, $w_j=1/m$, $\mu_j=E_hM_j$. Define
$$
 H_R(z)=\log E\exp\big(\sum_j z_j M_j/s_r\big).
$$
Uniformly on compact subsets of the product of right half-planes,
$$
 \frac1V\left[H_R(z)-\sum_j w_j F_R(z_j/s_r)\right]\longrightarrow0
 \tag{13}
$$
with every fixed derivative.

For real positive $z_j$ in a fixed compact interval, remove the at most $O_n(R^{d-1})$ strip sites to leave equal cubes of side $L=\lfloor R/n\rfloor$ in the cells. This changes the log expectation by at most $O_n(R^{d-1}/s_r)=o(V)$ since $1/(R\sqrt{g(r)})\le C R^{b-1}$. For the remaining cells use the fixed-exterior log moment comparison proving (7) in [trace.md](trace.md), successively removing each factor. It costs $O_n(s_L/s_r)$ in total. Thus the log expectation is $\sum_j L^d\psi(z_j/s_r)+O_n(s_L/s_r)$ after strip removal, again by (7). Replace $L^d$ by $w_j R^d$ using $0\le\psi(t)\le t$, and apply (7) at $R$. The combined additional error is $O_n(R^{d-1}/s_r+s_R/s_r)=o(V)$ by (S). This proves (13) on the positive orthant without differentiating any infinite-volume pressure.

The multivariate Lee–Yang theorem gives a nonvanishing moment generating function in the stated product by the same limit argument as in the lattice proof. The domain is simply connected, and we choose the logarithm real for real arguments. Its real part is bounded above on compact sets by $C V$ by the real bound (or FKG monotonicity of exponential moments in nonnegative fields). Its value at a positive real base point is $O(V)$. To see local boundedness of the normalized logarithm, connect the base point to each compact set in a larger bounded convex product with closure in the domain. Apply Borel–Carathéodory on complex lines along a bounded number of overlapping disks of uniform radius starting at the base point. The normalized functions form a normal family. Every limiting difference in (13) vanishes identically by the one-variable identity theorem in successive coordinates. Cauchy's formula gives derivative convergence.

At $z_j=h s_r$ the Hessian of (13) gives
$$
 v^{-1}\operatorname{Cov}_h(M_i,M_j)=w_i\mathbf1_{i=j}+o(1).
$$
The third derivative bounds $O_n(V)$ in $z$ imply convergence of the tilted centered characteristic function of $((M_j-\mu_j)/\sqrt v)_j$ to that of independent Gaussians of variances $w_j$, using a Taylor remainder $O_{n,t}(V^{-1/2})$ at each fixed Fourier vector $t$.

## 2. Return to an exact integer constraint

For $u_j\in[-\pi/2,\pi/2]$ choose the cell with largest $|u_j|$. Repeat the block packing proof of (3) entirely within that cell and condition on the exterior of the selected blocks, including all other cells. This gives (3) with $|u|=\max_j|u_j|$ and constants depending also on $n$. In particular at $u=t/\sqrt v$ the bound on the expanding Fourier cube, extended by zero, is dominated by an integrable function of $t$, for instance $C_n\exp(-c_n\|t\|_\infty^{d/(d-a)})$ with a sufficiently large prefactor. For the large-frequency part use $d/(d-a)<2$ and $V^{1-d/(2(d-a))}\ge1$.

Write $\varphi_w$ for the centered real Gaussian density of variance $w$. Independent lattice Fourier inversion in the $m$ coordinates yields
$$
 \left(\frac{\sqrt v}{2}\right)^m
 \Pr_h(M_j=l_j\ \forall j)
 =\prod_j\varphi_{w_j}\big((l_j-\mu_j)/\sqrt v\big)+o(1)
$$
uniformly on the correct component parities. The one-dimensional denominator satisfies $(\sqrt v/2)\Pr_h(M_R=k)\to\varphi_1(0)$ by (1) after tilting. The original law and tilted law conditioned on $M_R=k$ coincide exactly. Eliminate the last coordinate by $l_m=k-\sum_{j<m} l_j$, which automatically gives its parity. Hence the rescaled first $m-1$ variables have a local limit on compact sets with density
$$
 \frac{\prod_{j<m}\varphi_{w_j}(y_j)
 \ \varphi_{w_m}(-\sum_{j<m}y_j)}{\varphi_1(0)} .
$$
The mesh is $2/\sqrt v$ per coordinate. Riemann sums over compact sets give weak convergence since this density integrates to one. The joint limit is Gaussian with covariance $\operatorname{diag}(w)-ww^\top$.

## 3. Tightness and centering

We adapt the reserved-block argument for central conditioning of [Xu, §§9–12](https://nextrxiv.org/papers/NR-2026.1742) to a nonzero tilt. Split any bounded test $f$ into its two halves at the first-coordinate midpoint. For either half let $Y=Z_R(f_{\rm half})$. Reserve a 3D block of side $\lfloor R/5\rfloor$ strictly inside the opposite observed half (in the plane case the observed part of the block is the internal square). Conditional on the exterior of this block $Y$ is fixed. By (3) for the reserved block, inversion gives a uniform bound $C/\sqrt v$ on the conditional probability of hitting any prescribed total, since $(\lfloor R/5\rfloor/r)^d\asymp V$. Dividing by the denominator in §2 gives
$$
 E_h(|Y|^j\mid M_R=k)\le C E_h |Y|^j,\qquad j>0 .
$$
In the tilted state FKG bounds $E_h |Y|^2\le\|f\|_\infty^2$ by summing nonnegative covariances. Fourth moments are bounded by $C\|f\|_\infty^4$ as well. Indeed for $\|f\|_\infty\le1$ real, shift the individual marks in the tilted log partition function by $\zeta f_{\rm half}(x'/R)/s_r$ for $|\zeta|<A/2$. Real parts of marked fields remain positive. Lee–Yang and the same real upper bound give fourth cumulant $O(Vs_r^4)$ for the unscaled weighted sum, by Cauchy's formula. Use $v\asymp V s_r^2$ and the second moment bound. For complex tests split into real and imaginary parts. The two halves now give common second and fourth moment bounds under exact conditioning.

Approximate smooth tests uniformly by the partition step functions of §1, taking boundary representatives in $(0,1]^d$. The common second moment bound and §2 give finite-dimensional convergence. Fourth moments give uniform integrability for means and covariances. For $d/2<s'<s$, sum the second moment bound over Fourier modes with weights $(1+|j|^2)^{-s'}$ to obtain a uniform bound on the mean squared $H^{-s'}$ norm. Compact embedding into $H^{-s}$ gives tightness and proves the theorem. The constant mode vanishes identically already at finite $R$.
