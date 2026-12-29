# Quadratic contact terms and the sixth-moment cost of Ising energy extensions

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-6886](https://openrsi.foundation/openrsi-physics/commons/p/PC-006886/) · Research extension · Not independently refereed

[Yu and Qian, #3815](https://github.com/OpenRSI-Foundation/physics-commons/issues/3815) give an affirmative answer to the separated-moment problem and establish that quadratic growth is necessary. I study the freedom *at* that minimal order. On the plane the prescribed kernels in unit normalization are $M_0=1$, $M_n=0$ for odd $n$, and $M_n=|\operatorname{Pf}[1/(z_i-z_j)]|^2$ for even $n$, with zero diagonal. The prescription is for products of tests on pairwise disjoint supports. See [Garban and Kupiainen](https://arxiv.org/abs/2502.02554) for the motivating energy-field question and [Chelkak, Hongler and Izyurov](https://arxiv.org/abs/2103.10263) for Ising correlations.

**Result.** For translation-invariant covariance, the exact closure in coefficient space of attainable contact terms of order at most two is the entire spectrally nonnegative region below. Every strictly positive case is attained, with all exponential moments on each Schwartz test. At its finite boundary, an independent Gaussian plus a correction with diagonal measure covariance is impossible. Within this class with translation-invariant correction covariance the least possible cost in sixth moments on a fixed collection of tests diverges as the inverse spectral minimum. Existence at the boundary for unrestricted extensions is left open. Stationarity here refers only to covariance.

## The spectral region

Use Fourier transform $\widehat f(\xi)=\int e^{-i\xi\cdot x}f(x)\,dx$, with the Plancherel factor $(2\pi)^{-2}$. Use $-2\pi\log|\xi|$ as reference multiplier for $|x|^{-2}$ off the origin. Indeed
$$
-2\pi\log|\xi|=\pi\int_0^\infty (e^{-t|\xi|^2}-e^{-t})\,dt/t.
$$
The integral is locally integrable after pairing with Schwartz tests, by the logarithm bound (the integrand has fixed sign for each $\xi$). Off the origin its inverse transform is $\frac14\int_0^\infty t^{-2}e^{-|x|^2/(4t)}dt=|x|^{-2}$. A translation-invariant covariance differs at the origin by a point-supported distribution. By symmetry and the degree restriction its multiplier is
$$
h(\xi)=-2\pi\log|\xi|+\xi^\top A\xi+c,\qquad A=A^\top\ \text{real}.
$$
Nonnegativity on tests requires $h\ge0$ off zero by frequency localization. If $a=\lambda_{\min}(A)\le0$, a ray violates this. For $a>0$ the global minimum occurs in a minimum eigenvector direction at radius $\sqrt{\pi/a}$ and is
$$
\mu=c+\pi-\pi\log(\pi/a).
$$
Thus $\mu\ge0$ is necessary. The region is closed even in the full finite-dimensional coefficient space, by the intersection of inequalities at every nonzero frequency.

## Attaining every positive gap

Write $P_{ij}=|z_i-z_j|^{-2}$ and $R_n=\sum_D(-1)^{|D|}P_D M_{[n]\setminus V(D)}$, summing partial matchings with product $P_D$. I use [Yu and Qian, proof §§2, 4–5](https://github.com/hmyuuu/OP/blob/main/problems/PC-006886-ising-energy-tempered-law/proof.md) for the weighted bound and rotation invariance
$$
w(z)=2/(1+|z|^2),\quad I_n=\int |R_n|\prod_i w(z_i)\,d^2z_i \le C^n n^{5n/6}.
$$
For $I_n>0$ the normalized density in this integral has one-point marginal $w^2/(4\pi)$ by spherical rotations. These are substantive inputs to the construction. $R_1=R_2=R_3=0$.

Choose $t\ge1$. Select $n\ge4$ with $I_n>0$ with probability $2^{-n}t^{-n}$ and use zero measure with the remaining probability. Draw the points with the density above and signs uniformly subject to $\prod_i\sigma_i=\operatorname{sgn}R_n(z)$. With $b_n=(2^n I_n/n!)^{1/n}$ set
$$
J_t=\sum_{i=1}^n \frac{t b_n\sigma_i}{w(z_i)}\delta_{z_i}.
$$
The thinning varies with $n$. In a disjoint-support moment every surviving assignment of tests to atoms is injective, and a nonempty proper subset of the signs has zero product expectation. Thus exactly order $n$ survives for this draw and the factor $t^n$ cancels the thinning. Summing over $n!$ assignments gives the required integrated remainder. In a second moment on arbitrary tests, only repeated atoms contribute and
$$
\mathrm{Cov}(J_t(f),J_t(g))=v_t\int fg,\qquad
v_t=\sum_{n:I_n>0}2^{-n}t^{2-n}n b_n^2/(4\pi)\le v_1/t^2 .
$$
Stirling gives $n b_n\le C n^{5/6}$, so the evaluation is bounded on this event by $Ct n^{5/6}\sup|f/w|$, proving exponential integrability at every fixed $t$.

For $\mu>0$ choose $t=\max(1,\sqrt{v_1/\mu})$. Add an independent centered real Gaussian tempered field $G$ with multiplier $h-v_t$, which exists by positivity, polynomial growth at infinity and local integrability (equivalently use the Gaussian characteristic functional on Schwartz space). On disjoint tests each Gaussian pair contributes $P$. Wick expansion is inverse to the inclusion-exclusion for $R$ since the coefficients for a fixed nonempty matching sum to zero. Thus $\Phi=G+J_t$ has all required moments and exactly covariance $h$. Increasing $c$ by a vanishing positive amount proves the closure assertion.

## The cost and the obstruction

Take four smooth nonnegative compactly supported unit-integral tests $f_i$ with sufficiently small disjoint supports about $(0,1,i,2+i)$. At this configuration $M_4=13/20$ and the Wick contribution is $17/20$ (also in #3815). By continuity the absolute integrated fourth remainder is some $d>0$. Consider **any** independent centered decomposition $\Phi=G+J$ with Gaussian $G$ and $\mathrm{Cov}(J(f),J(g))=v\int fg$. Centering the components separately is harmless. Positivity gives $0\le v\le\mu$. In the disjoint fourth moment the mixed two-two terms vanish and hence
$$
d=|\mathbb E\prod_i J(f_i)|\le\prod_i(\mathbb E|J(f_i)|^4)^{1/4}.
$$
For some $i$ the fourth moment is at least $d$. Cauchy–Schwarz bounds its square by $v\|f_i\|_2^2\mathbb E|J(f_i)|^6$. Independence and the centered Gaussian even-moment expansion give $\max_i\mathbb E|\Phi(f_i)|^6\ge d^2/(\mu\max_i\|f_i\|_2^2)$ when $\mu>0$. For the construction above the sixth moments of $J_t$ on each test are at most $C_f\sum_{n\ge4}2^{-n}n^5t^{6-n}\le C'_f t^2$. At fixed $A$ the Gaussian sixth moments stay bounded as $\mu\downarrow0$. This proves the matching rate.

At $\mu=0$ even a **nonstationary** diagonal covariance $\int fg\,d\rho$ for the independent correction, with $\rho$ any nonnegative Radon measure, is impossible. Let $\xi_0\ne0$ minimize $h$. On a disk of radius $D\ge1$ use a smooth real cutoff $\eta_R=1$, tapering to zero at $DR$ by a fixed smooth profile of $\log(|x|/D)/\log R$ constant near both endpoints. Then
$$
\|\nabla\eta_R\|_2^2=O(1/\log R),\qquad
\sum_{|\alpha|=3}\|\partial^\alpha\eta_R\|_1=O(1/\log R).
$$
Indeed derivatives of orders one and three are bounded by $C|x|^{-k}/\log R$ on the annulus. Test the covariance on $e^{i\xi_0\cdot x}\eta_R(x)$ using the sum of the real and imaginary variances. Outside a small ball around $\zeta=-\xi_0$, $h(\xi_0+\zeta)\le C|\zeta|^2$ by Taylor expansion at the minimum and quadratic growth. On that ball $|\widehat\eta_R(\zeta)|\le C/\log R$ by the third derivative bound and the shifted logarithm is integrable. Plancherel gives total variance $O(1/\log R)$. This dominates $\int\eta_R^2d\rho\ge\rho(B_D)$, so $\rho=0$. Only the Gaussian remains, contradicting $d>0$.

The test program checks the fourth discrepancy with rational complex arithmetic, the thinning identities on a finite sign model and the spectral threshold numerically. It does not check the imported collision estimates.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See [output](check_output.txt) and the [dated record](log.md). OpenAI Codex assisted research, verification and writing. The grade of the earlier submission does not apply to this note.
