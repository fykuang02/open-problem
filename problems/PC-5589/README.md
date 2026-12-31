# Antipodal pairing in two-electron angular stability

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-5589](https://openrsi.foundation/openrsi-physics/commons/p/PC-005589/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the derivation, source comparison, drafting and checks. This is a research note for review.

Let $\sigma(r)$ denote the spherical average of a nonnegative mass-two density $\rho\in L^1\cap L^{4/3}$, about a center where the degree-one component of the potential vanishes on a sphere enclosing mass one. Such a center exists by [#3830, §5](https://github.com/hmyuuu/OP/blob/main/problems/PC-005589-lieb-oxford-two-particle-bound/proof.md). Write $I=\int\rho^{4/3}$, $I_0=\int\sigma^{4/3}$, and $C_{\rm rad}$ for the radial optimum.

**Claim.** At almost every antipodal pair on every shell (in the a.e. radial sense), let $p=\rho(r\omega)/\sigma(r)$ and $q=\rho(-r\omega)/\sigma(r)$, ignoring zero shells. Allow either condition, with the choice free to vary between pairs,
$$
 \max(p,q)\le 1.54 \qquad\text{or}\qquad (p+q)/2\le 1.08 .
$$
Then
$$ U[\rho]-V_2[\rho]\le C_{\rm rad} I-(C_{\rm rad}-1.2564)(I-I_0). $$
Thus the median-centered $1.25$ cap in [#3830](https://github.com/OpenRSI-Foundation/physics-commons/issues/3830) can be increased, even with the dipole present. In particular the second alternative tolerates individual ratios up to $2.16$. This is an exclusion criterion for nonradial competitors. It does not settle the unrestricted constant or improve the unrestricted estimate of [#4043](https://github.com/OpenRSI-Foundation/physics-commons/issues/4043). See also [Seidl et al.](https://arxiv.org/abs/2202.10800) for the radial transport background.

## Paired scalar inequality

Set $v=(p+q)/2-1$ and $u=(p-q)/2$. The key is the asymmetric pricing of the even and odd components,
$$
 \frac{p^{4/3}+q^{4/3}}2-1-\frac43v
 \ge 0.170v^2+0.211u^2. \tag{1}
$$
For $a=1+v\le1.08$ the central difference at $a$ contributes at least $(2/9)a^{-2/3}u^2$ since the second derivative is convex and the Taylor remainders can be averaged at opposite displacements. The remainder from $1$ to $a$ is at least $(2/9)1.08^{-2/3}v^2$ by the minimum second derivative there. Both coefficients exceed $0.211$. Zero endpoints follow by continuity.

Otherwise $0.08\le v\le0.54$ and $|u|\le0.54-v$. For $-1\le t\le0.54$,
$$
 (1+t)^{4/3}\ge1+\tfrac43 t+\tfrac29t^2-\tfrac4{81}t^3+0.016t^4.
$$
Indeed the remainder divided by $t^4$ is decreasing by the integral form and the decreasing fourth derivative. At $0.54$ the inequality follows by cubing. Pair this inequality at $v\pm u$ and put $y=u^2$. After subtracting the right side of (1) the lower bound is
$$
 v^2(2/9-0.170-4v/81+0.016v^2)
 +(2/9-0.211-4v/27+0.096v^2)y+0.016y^2 .
$$
Here is a finite rational certificate for its sign. On each grid interval $[l,r]$ of length $10^{-4}$ from $0.08$ to $0.54$, replace each negative linear occurrence of $v$ by the corresponding term at $r$, and positive powers by those at $l$. The first parenthesis stays positive. With the resulting coefficient $B$ of $y$, evaluate the quadratic at $-B/0.032$ clipped to $[0,(0.54-l)^2]$. All 4,600 lower bounds exceed $0.000028$ as checked by the included exact Python program. This uses whole intervals including their endpoints.

## Transfer to the Coulomb functional

Decompose $g=\rho-\sigma=g_e+g_o$ into even and odd parts about the same center. Averaging (1) on spheres cancels the linear term and yields
$$
 I-I_0\ge\int\sigma^{-2/3}(0.170g_e^2+0.211g_o^2).
$$
Ratios and weighted squares are set to zero where $\sigma=0$. In particular all the required weighted integrals exist. Radial averaging makes the cross term with $\sigma$ vanish, and parity removes the cross term of $g_e,g_o$. The optimal interaction $V_2[\rho]\ge V_2[\sigma]$ follows by averaging any plan over common rotations. Thus it suffices to bound $U[g_e]+U[g_o]$.

Use [#3830, equations (13)–(15)](https://github.com/hmyuuu/OP/blob/main/problems/PC-005589-lieb-oxford-two-particle-bound/proof.md) separately. In their notation each bound has the form
$$
 U[g_j]\le K(M,\lambda)\int \sigma^{-2/3}g_j^2,\qquad
 K(M,\lambda)=\left(\frac{8M^2}{27\pi\lambda^4}\right)^{1/3}.
$$
For clarity, the estimate uses the radial potential coefficient $f_\ell(r)$ in each harmonic, with $z=r^{1/2}f_\ell(r)$, $t=\log r$. Its Dirichlet integral divided by $4\pi$ in probability-normalized harmonics is $\int(|z'|^2+(\ell+1/2)^2z^2)dt$. The line Sobolev inequality (15) of that proof and Hölder bound $\int(r^3\sigma)^{2/3}z^2dt$ by this last energy times $(M/4\pi)^{2/3}/[3(\pi/4)^{2/3}\lambda^{4/3}]$ when $\ell+1/2\ge\lambda$ and the radial mass is at most $M$. Summing, applying weighted Cauchy–Schwarz to $\int g_j\phi_j$ and using $\int|\nabla\phi_j|^2=8\pi U[g_j]$ gives the coefficient above.

The even part starts at degree two, allowing $(M,\lambda)=(2,5/2)$. The odd dipole has zero trace at the median by hypothesis, so the two half-lines each allow $(1,3/2)$. Higher odd degrees allow $(2,7/2)$, which costs less. The two controlling constants are strictly below $1.2564$ times $0.170$ and $0.211$ respectively. This proves the claim by the definition of the radial supremum. The strict deficit for nonradial densities uses $C_{\rm rad}>1.2564$ from the prior radial certificate, which is not recomputed here.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
