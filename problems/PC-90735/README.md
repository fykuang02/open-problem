# Gaussian charge fluctuations through a finite slab and a rate for the thermal Casimir law

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90735](https://openrsi.foundation/openrsi-physics/commons/p/PC-090735/) · Research extension · Pending independent review

## Results and dependencies

Use the weak-coupling window $\beta/\sigma\le 1/100$, $\rho\sigma^3\le 1/10000$ and **fixed** positive thicknesses. The leading force in [#5726](https://github.com/OpenRSI-Foundation/physics-commons/issues/5726) was obtained by [Xinyi Bai, #6422](https://github.com/OpenRSI-Foundation/physics-commons/issues/6422). Denote the [pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/1920a9f845fcf806224916852a7fad54742c7b87/pc-90735/PROOF.md) by P. These extensions take P's field positivity, fluctuation estimates through (70) and ensemble comparisons as inputs. I have not independently proved those inputs. For context see [Buenzli and Martin](https://arxiv.org/abs/cond-mat/0407808) and [the plane-wall correlation problem](https://arxiv.org/abs/cond-mat/0102491).

Use fixed length units, for example $\sigma$ as reference. Write $b(u)=\log\log u/\log u$ for sufficiently large dimensionless arguments.

**Canonical force.** For the two slabs of the card, of arbitrary fixed thicknesses,
$$
 \limsup_{L\to\infty}\left|\beta d^3 f_L(d)+\frac{\zeta(3)}{8\pi}\right|
 =O\big(\sqrt{b(d/\sigma)}\big).
$$
The estimate is only a rate bound, and does not resolve an inverse fourth-power coefficient.

**Charge law.** Use P §5's isolated periodic grand-canonical slab of thickness $a$, $-a\le x\le0$ and $y\in\mathbb T_R^2$. The pair interaction is $G$, the Green function of $-\Delta/(4\pi)$ on $(-R,R)\times\mathbb T_R^2$ with Dirichlet ends. Both signs have activity $z\exp(-\beta h(x,x)/2)$ with $z\in[\rho/4,2\rho]$ and $h$ the regular part of $G$ at coincidence. There are hard cores of diameter $\sigma$. For real Schwartz tests on $\mathbb R^2$ form
$$
 Z_u(f)=\sum_j q_j\,u^{-1/2}\sum_{m\in\mathbb Z^2} f((y_j+mR)/u).
$$
Take $R\to\infty$ first, then $u\to\infty$. These variables have centered Gaussian finite-dimensional limits with covariance
$$
 V(f,g)=\frac1{2\pi\beta}\int_{\mathbb R^2}
 |p|\,\widehat f(p)\overline{\widehat g(p)}\,\frac{dp}{(2\pi)^2},
 \qquad \widehat f(p)=\int e^{-ip\cdot y} f(y)\,dy .
$$
In fact for each $T<\infty$,
$$
 \limsup_{R\to\infty}\sup_{|t|\le T}
 |\mathbb E e^{t Z_u(f)}-e^{t^2 V(f,f)/2}|=O_{f,T}(b(u/\sigma)).
$$
This interpretation by limsup does not require first establishing a unique limiting slab state. The covariance kernel off the diagonal is $-1/(4\pi^2\beta |y|^3)$ by differentiating $s/(2\pi(s^2+|y|^2)^{3/2})$, the inverse transform of $e^{-s|p|}$. This statement concerns the **whole** fixed slab in the indicated ensemble. In particular the coefficient cannot be divided by two to prove the pointwise, single-wall, canonical Milestone 3 with its different order of limits.

## 1. One average for both problems

Measure lengths in fixed units below. Write $k\in(2\pi/R)\mathbb Z^2$, $r=|k|$, using a real orthonormal sine-cosine basis $e_k$ as in P (40). For $x_A=\sigma/2$ let $a_k=\widehat G(x_A,x_A;k)$ and
$$
 Q_k=\sum_j q_j e_k(y_j)\frac{\widehat G(x_j,x_A;k)}{a_k},
 \qquad \lambda_k=1-\beta a_k\mathbb E Q_k^2 .
$$
Translation invariance diagonalizes this covariance in the stated basis, including equal sine and cosine variances. From P (52), $0\le\lambda_k\le1$. We claim, with $w(v)=v^{-1}(1+v)^{-6}$,
$$
 \limsup_{R\to\infty}\frac{u^2}{R^2}
 \sum_{r\ge10/R} w(ur)\lambda_k \le C b(u). \tag{1}
$$

Here are details of how parameters in P §§5.3–5.5 are used. Choose
$J=\lfloor\log u/\log\log u\rfloor$, $M_0=\lceil\sqrt J\rceil$, $\ell_1=C J$ and $\ell_{j+1}=M_0\ell_j$. Fix $C$ sufficiently large for the physical parameters. Then $\ell_{J+1}\le u^{3/4}$ eventually. For fixed $u$ take $R$ sufficiently large for all box hypotheses. P (63),(66) at the selected pair $\ell',\ell=M_0\ell'$ yield $m_0\ge1/2$ and the low-frequency estimate just after P (71). In particular there are nonnegative weights $\omega_p=S_R(p)/R^2$ from the centered empirical-density observable of P §5.5 satisfying
$$
 \sum_p\omega_p\le C,\qquad
 \sum_{|p|\le1/\ell'}\omega_p\le C/J .
$$
Use P (70), $\widehat G(0,0;q)\le C/(|q|+1/R)$ and $a_k\ge c/r$ for $r\ge10/R$. They give
$$
 \lambda_k\le C\left[r+e^{-rR}
       +\sum_p\omega_p\frac{r}{|k+p|+1/R}\right].\tag{2}
$$
The constants here are uniform in the scale ladder. In the denominator estimate leading to (70) the one-point, short-distance and integrated depth errors depend on thickness and thermodynamic parameters only. The density-change term costs at most a constant times $\ell^{-2}$ and the normalization costs $m_0^{-2}\le4$. These are the uniform versions of P's estimates needed here. The reflected slab in P §5.5 obeys the same bounds after translation to its surface with $R$ taken large at fixed separation.

The first two terms in (2) contribute $O(u^{-1}+u/R)$ to (1). For the last term the convolution to bound is at most
$$
 \frac{u}{R^2}\sum_k\frac{(1+u|k|)^{-6}}{|k+p|+1/R}.
$$
On $|k+p|\le1/u$ the sum of inverse denominators divided by $R^2$ is $O(1/u+1/R)$ by counting concentric lattice shells. On the complement use $1/(|k+p|+1/R)\le u$ and $R^{-2}\sum_k(1+u|k|)^{-6}\le C/u^2$. This gives $O(1)$ uniformly in $p$, also with exponent 5. If $|p|>1/\ell'$, split at $|k|=|p|/2$. Below this cutoff the inverse denominator is at most $2\ell'$. Above it remove one power of the decaying weight for a factor at most $2\ell'/u$, then use the exponent-5 bound. The resulting $O(\ell'/u)$ and the small-$p$ mass estimate prove (1).

## 2. Force error

Put $u=d-\sigma$. In P (53) the Jensen loss per mode relative to the ideal determinant is weighted by $\alpha_k^2/(1-\alpha_k^2)\le1/(e^{2ur}-1)\le Cw(ur)$, and the omitted $r<10/R$ terms cost $O(1/(Ru))$ by P Lemma 5.1. Thus the loss after sending $R\to\infty$ is $O(b(u)/u^2)$, uniformly in the activities. Using the matching ideal upper bound and the free-space comparison in P Proposition 4.4, the dimensionless excess log partition function per area has leading value $\zeta(3)/(16\pi u^2)$ with this error. The uniform upper and lower shifts pass through the common infimum in P Proposition 3.3, giving the same estimate for the canonical excess $\Delta s(d)$ in P (73). Replacing $u$ by $d$ costs $O(d^{-3})$.

In P §6 the limiting canonical force lies between the backward and forward difference bounds for $\Delta s/\beta$ at step $\theta d$, up to $C\theta/(\beta d^3)$ on either side by the semiconvexity and ensemble gap bounds (76) and Lemma 6.2. This holds for each fixed $d$ at any $0<\theta<1/4$ for large $d$. After multiplying by $\beta d^3$ the leading term contributes $-\zeta(3)/(8\pi)+O(\theta)$ and the error contributes $O(b(d)/\theta)$. Set $\theta=\sqrt{b(d)}$. The thermodynamic limit precedes this optimization.

## 3. Recovering a generating function from a variance deficit

For a real Dirichlet test $h_0$ in the periodic box put $D(h_0)=\int|\nabla h_0|^2/(4\pi)$ and let $Q(h_0)$ pair the charges with the uniform-ball averages of $h_0$ at the particles, of radius $\sigma/2$. Under P's positive sine-Gordon field law $\nu$ for the isolated slab, let $Y(h_0)$ be the Gaussian linear coordinate in direction $h_0$, of variance $D(h_0)$ before tilting. Completing the Gaussian square, **with imaginary field probe**, gives
$$
 \mathbb E e^{t Q(h_0)}=
 e^{t^2 D(h_0)/(2\beta)}
 \mathbb E_\nu\cos(tY(h_0)/\sqrt\beta).
 \tag{3}
$$
Indeed expanding the field weight as in P Lemma 5.1, the covariance of this coordinate with a smeared field is the ball average of $h_0$. The two imaginary insertions give a real charge probe, whose sign is immaterial by symmetry. The coordinate is defined by Gaussian isometry, or approximation by smooth functions. The field weight is bounded at fixed box by the finite hard-core grand sum with unit-modulus phases. Thus (3) also holds for the piecewise smooth finite-energy extensions below. In particular
$$
 D(h_0)-\beta\,\mathrm{Var}\,Q(h_0)=\mathbb E_\nu Y(h_0)^2\ge0 .
$$
The left side controls the relative error from the Gaussian moment generating function by $t^2/(2\beta)$ times this deficit, since $1-\cos x\le x^2/2$.

Use the extension $h_k(x,y)=e_k(y)\widehat G(x,x_A;k)/a_k$. Its energy is $1/a_k$ by the Green identity. Harmonicity on the smearing balls gives $Q(h_k)=Q_k$. By (41) of P, $1/a_k\le C(r+1/R)$ and $1/a_k\to r/(2\pi)$ in the continuum Fourier limit for fixed $r>0$. The deficit of a real linear combination $\sum b_k h_k$ is $\sum b_k^2\lambda_k/a_k$ by orthogonality.

## 4. Removing the harmonic weight

Choose an even smooth frequency cutoff equal to one near zero and supported at small fixed $r\le r_0$. Take $b_k$ as the real Fourier coefficients of the periodized test in $Z_u$ after this cutoff. For each $N$, $|b_k|^2\le C_N u^3 R^{-2}(1+ur)^{-N}$. Hence the deficit of the harmonic extension is $O(b(u))$ in limsup by (1) and the negligible $O(u^3/R^3)$ from $r<10/R$. Its energy tends to $\beta V(f,f)$ up to $O_N(u^{-N})$ by Riemann sums and Schwartz decay.

For the unweighted physical charge use a second extension $g_k=e_k(y)c_k$ on the expanded slab $[-a-\sigma/2,\sigma/2]$, where $c_k$ is the reciprocal of the three-dimensional uniform-ball Fourier multiplier at $(0,k)$. Thus $c_k=1+O(r^2)$ for small $r$ and the smeared value is exactly $e_k$. Extend on either exterior interval by solving $-g''+r^2g=0$ in the depth variable with zero value at the box end. Then
$$
 D(g_k-h_k)\le C(r+R^{-1})^2 .
$$
Indeed on the fixed expanded slab the harmonic depth profile of $h_k$ differs from 1 by $O(r+R^{-1})$ and has derivative of that order by the hyperbolic sine formula in P (41). On the exterior intervals the energy for unit boundary amplitude is $r\coth(r l)/(4\pi)$ with $l$ the exterior length, interpreted by continuity at zero. This is $O(r+1/R)$ times the squared boundary difference for the difference profile. Summing by orthogonality gives $D(\sum b_k(g_k-h_k))=O(u^{-1})$ in limsup. The field variance of the difference is bounded by this energy via (3). Thus the new deficit is still $O(b(u))$ by the triangle inequality for the field standard deviation, and the change in energy is $O(u^{-1/2})$. Equation (3) proves the claimed rate for the cutoff test.

Finally the discarded free-space function is $u^{-1/2}g_u(y/u)$ where $\widehat g_u(p)$ equals $\widehat f(p)$ times one minus the cutoff evaluated at $p/u$. Every Schwartz seminorm of $g_u$ decays faster than any power of $u$ by Fourier inversion. In the periodically repeated configuration the hard core and fixed slab thickness bound the particle count above every unit lateral square by a fixed constant. Summing the absolute discarded test over such squares gives $O_N(u^{-N})$ for every $N$, deterministically. This removes the cutoff in the moment generating function. Applying the result to linear combinations gives the joint Gaussian law.

The script checks the ladder growth, ball multiplier, Dirichlet difference cost and the factor from a Gaussian test. It does not test the microscopic input estimates.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. Requires SciPy. See the [output](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, checks and writing. Earlier grades do not apply to these results.
