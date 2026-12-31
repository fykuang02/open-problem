# A gcd transition with the fundamental absent, and a single-mode bound on the integer ring

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90877](https://openrsi.foundation/openrsi-physics/commons/p/PC-090877/). Related threads include [#8556](https://github.com/OpenRSI-Foundation/physics-commons/issues/8556) · [#7988](https://github.com/OpenRSI-Foundation/physics-commons/issues/7988) · [#7215](https://github.com/OpenRSI-Foundation/physics-commons/issues/7215).

I take the comparison and ring estimates of [Yue Ma, #8556, written proof](https://github.com/yuema137/physics-commons-tasks/blob/7a7b98f9da6bbfbbe724f8023114e1d93bbaf55b/results/pc-090877-schmid-transition/proofs/main-theorem.md) as inputs, with section numbers below referring to that version. See the [credit and dependency list](https://github.com/yuema137/physics-commons-tasks/blob/7a7b98f9da6bbfbbe724f8023114e1d93bbaf55b/results/pc-090877-schmid-transition/README.md), including [A. Canli](https://github.com/arhancanli/physics-papers/tree/c9101226d5a936368e24361d91426cac9ff1c224/schmid-transition) and [Haoyu Sun, #7988](https://github.com/DavetheSlayer/physics-commons-solutions/blob/5fe359167a28c9bd31cdf2ec60f99158df9d9c59/pc-90877/proof.md). The original off-critical cosine problem is already addressed by #8556. I treat two gaps explicitly left in its §§10(d) and 10(c). The extensions here are mathematical arguments and have no Lean certification.

## 1. Transition determined by the common divisor

In the winding-free model replace the cosine reward by
$$
 \int_0^\beta \sum_{p\ge1} J_p\cos(p\varphi(t))\,dt,\qquad
 0<\sum_p J_p<\infty,\quad J_p\ge0 .
$$
A common shift of phase is allowed. Keep the capacitance positive and either the Ohmic kernel or the fixed finite cutoff of Beyond (b). Use the card’s $M=1/(2E_C)$ as the quadratic coefficient of $\omega^2$ inside the inverse propagator. Let $h=\gcd\{p:J_p>0\}$. For nonzero positive Matsubara frequencies tending to zero, uniformly in admissible $\beta$, the mobility tends to
$$
 \begin{cases}
 1 & \alpha<h^2,\\
 0 & \alpha>h^2 .
 \end{cases} \tag{1}
$$
This includes $-J_2\cos(2\varphi)-J_3\cos(3\varphi)$ as potential energy with $J_2,J_3>0$. In that example even $1<\alpha\le4$ gives the superconducting limit. Dropping all but a single harmonic cannot show this.

Rescale the phase to $h\varphi$, which gives an integer number of periods of the uniform constant mode and replaces $(\alpha,M)$ by $(\alpha/h^2,M/h^2)$ without changing the mobility or the cutoff frequency. Hence assume $h=1$.

For $\alpha<1$ use §9.5. The extension of that argument described in §10(d) also covers summable coefficients: the potential is even, in the positive cosine class and bounded in modulus by $G=\sum J_p$. At fixed $\beta$ all covariance comparisons pass from finite truncations by dominated convergence before taking any frequency limit. In the pinned bridge step on a cell of length $a\in[M,2M]$, the multiplicative bridge factor lies in $[e^{-Ga},e^{Ga}]$ for every integer increment. The even Gaussian increment weights multiplied by these factors therefore satisfy the same uniform adjacent-coefficient test as in §9.5, step 1, with $G$ in place of the scalar coupling. The rest of that proof, including the comparison with infinite cutoff and the monotonicity extraction in step 5, uses no other feature of the potential.

For $\alpha>1$ retain a **finite** set $P$ of positive harmonics with gcd one. Such a set exists by stabilization of successive gcds. Dropping terms increases neutral variances by the Ginibre comparison of §2. It suffices to bound them from above for $P$.

### A convolution lemma on different sublattices

Suppose the positive sequences $g_p(k)$, $k\in\mathbb Z$, have finite weighted sums $\sum_k(1+k^2)g_p(k)$ and satisfy
$$
 g_p(k)^2\le K_p g_p(k-1)g_p(k+1),\qquad K_p\ge1.
$$
Define $F_m=\sum_{\sum p k_p=m}\prod_{p\in P}g_p(k_p)$. For **any** integer Bézout vector $\sum p b_p=1$,
$$
 F_m^2\le\left(\prod_p K_p^{b_p^2}\right) F_{m-1}F_{m+1}. \tag{2}
$$
Indeed $\log g_p(k)+k^2\log K_p/2$ is discretely convex, giving the centered inequality at separation $|b_p|$ with factor $K_p^{b_p^2}$. Multiply, take square roots and sum on the fiber of $m$. Cauchy–Schwarz applies because translation by $\pm b$ bijects that fiber with the two neighboring ones. Every $F_m>0$ by Bézout, with finite weighted sum by finite convolution. For $P=\{2,3\}$ one can take $(-1,1)$.

### Why that convolution can be used in the junction

The harmonic factors **do not** ordinarily decouple when averaged over a single noisy cell. Change the comparison covariance before integrating anything out. Use the cell construction of §9.4 at scale $\ell=1/\omega$, with test $v(dt)=\ell^{-1}\rho(t/\ell)dt$ from §9. Use Riemann sums for the retained potentials, dropping the same exterior potentials as in that theorem. At a retained time introduce one copy of the field per $p$, initially identical. The potential on copy $p$ is a positive cosine of its $p$-fold field. Label real comparison charges by $\mu_p$ on the copies, with neutrality imposed on their **sum**, and write $\mu_{i,p}$ for the restriction to cell $i$. These charges pair with the fields, so in a Fourier expansion the factor $p$ is included in the charge.

With $m_P=|P|$, the covariance bound (9.2) for $\sum_p\mu_p+c v$ has the same coarse part as in §9.4, now using the **sum** of the cell masses over all harmonics. Bound the error by
$$
 \kappa\sum_i\left|\sum_p\mu_{i,p}+cv_i\right|_*^2
 \le 2\kappa m_P\sum_{i,p}|\mu_{i,p}|_*^2+
 2\kappa c^2\sum_i|v_i|_*^2 .
$$
Here $|\cdot|_*^2$ is the local Gaussian covariance form of §3, so this is ordinary Cauchy–Schwarz. Thus in (B) of Proposition 4.1 we may use independent copies of the cell noise of §9.4, one per harmonic per cell, multiplied by $\sqrt{m_P}$. The coarse field is still shared and the test error unchanged. The covariance comparison works on the enlarged list of field variables by Lemma 2.1(b), including initially coincident variables by its regularization. Equivalently apply the proof of Proposition 4.1 with a separate site index $(t,p)$, assigning all copies to the original coarse cell. The multiscale comparison is still made **once**, before the noise integration. No order property of the integrated factors beyond its stated hypotheses is presumed.

The resulting site weight is exactly
$$
 F_i(X)=\prod_{p\in P} \mathbb E\exp\!\left(
 J_p\int_{i}\cos(pX+pY_{i,p}(t))\,dt\right).
$$
Its $p$th factor has Fourier coefficients $g_{i,p}(k)$ on $p\mathbb Z$. Lemma 9.2 applies in variable $pX$ with noise $pY_{i,p}$ of variance bounded by $4\kappa m_P p^2$. Hence its $K_{i,p}$ is uniformly bounded at fixed macroscopic ring size $N$, since the retained cell lengths stay in a compact positive interval independent of $\ell,\beta$ by (9.1). The same bound holds before the Riemann limit. The sequences are symmetric, positive with finite second moments by the smooth bounded cell integrands. Formula (2) proves precisely condition (H) for the whole site, uniformly for that $N$. This is the extra input missing for a collection of higher harmonics.

Now Proposition 4.1 and the small-ring bound used in §9.4 give
$$
 \mathrm{Var}(v)\le C(\varepsilon_N+1/N)+C_N/\ell,
 \qquad \varepsilon_N\longrightarrow0.
$$
Only the scale required before the estimate applies and the vanishing fixed-$N$ errors need depend on the new cell constants. Send $\ell$ and then $N$ to infinity. The reflection positivity argument of Lemma 9.3 is unchanged for a real even potential, which factors across the reflection. The same lower bound on the test variance by a constant times the mobility as in §9.4 proves (1).

## 2. From the integer-ring average to each individual frequency

Independently, consider §10(c)’s ring of $N$ heights in $2\pi\mathbb Z$ modulo common translation with precision $(\alpha/2\pi)|2\sin(k/2)|$ on the nonzero modes $k=2\pi j/N$. Denote the variance of the normalized Fourier component by $P_N(k)$. Then
$$
 r_N(k)=(\alpha/2\pi)|2\sin(k/2)|P_N(k)
 \longrightarrow 0\quad(\alpha>1),\qquad
 r_N(k)\longrightarrow1\quad(\alpha<1)
$$
as $k\downarrow0$, including sequences with $j$ fixed. At $\alpha=1$ the already-known identity gives $1/2$. This says nothing about the critical value of the continuum junction.

**Two reflection planes.** Add a small positive mass $\epsilon$ to the precision before imposing integrality. The underlying real Gaussian on the circle is reflection positive about both sites and bonds. Indeed with $a=\alpha/(2\pi)$ its covariance is a positive mixture of nearest-neighbor resolvents since
$$
 (\epsilon+a\sqrt x)^{-1}=
 \int_0^\infty\frac{a\sqrt t}{\pi(\epsilon^2+a^2 t)}\frac{dt}{t+x}
$$
by elementary partial fractions. For the circle Laplacian the kernel of $(t-\Delta)^{-1}$ at distance index $0\le n\le N$ is a positive multiple of $u^n+u^{N-n}$, $u+u^{-1}=2+t$, $0<u<1$, by the difference equation. Thus the cross-covariance on either half is positive semidefinite as a sum of rank-one forms. This gives Gaussian reflection positivity, for example by testing exponentials of linear forms and expanding the cross exponential in nonnegative powers. Multiply by identical one-site positive pins $\exp(\lambda\cos X)$ on both halves, splitting fixed-site factors equally. Reflection positivity persists. At fixed mass send $\lambda\to\infty$ with normalized pins, obtaining the massive integer Gaussian by ordinary concentration in each period and Gaussian tails.

Let $g_n=\mathbb E[X_0 X_n]$ in that massive integer law, extended with $g_N=g_0$. It follows that both Hankel matrices
$$
 (g_{i+j})_{0\le i,j\le\lfloor N/2\rfloor},\qquad
 (g_{1+i+j})_{0\le i,j\le\lfloor(N-1)/2\rfloor}
$$
are positive semidefinite. These indices also describe the two reflections on odd rings with a fixed vertex on one boundary and an edge on the other.

**Fourier order.** For circle modes $0<k<k'\le\pi$ the polynomial
$$
 p(t)=\sum_{n=0}^{N-1}(\cos(kn)-\cos(k'n))t^n
$$
is nonnegative on $[0,\infty)$. Indeed the cosine sum is $(1-t^N)(1-t\cos k)/(1-2t\cos k+t^2)$ and its derivative in the cosine variable is $(1-t^N)t(1-t^2)/(1-2t\cos k+t^2)^2\ge0$. A real polynomial of degree $D$ nonnegative on that half-line is a sum of squares of degree at most $\lfloor D/2\rfloor$ polynomials plus $t$ times squares of degree at most $\lfloor(D-1)/2\rfloor$. Factor $p(x^2)$ into a complex polynomial times its conjugate, take real and imaginary squares and average at $\pm x$. Thus the functional $t^n\mapsto g_n$ is nonnegative on $p$ by the two matrices. This proves decreasing Fourier variance. Removal of the mass preserves the order on nonzero modes. Indeed after fixing a representative modulo common integer shifts, the Gaussian sum over shifts divided by its zero-shift-center counterpart tends uniformly to one by a shifted Gaussian Riemann sum. The remaining centered Gaussian factor is at most one and converges to one, so finite-dimensional Gaussian tails justify taking moments.

**Extraction.** For $\alpha>1$ use the averaged conclusion in §10(c) with $\ell=1/k$, $N\ge 4\ell$, and $v'_i$ the masses of $\ell^{-1}\rho(t/\ell)dt$ in unit cells. For $k/2\le k'\le k$ the Fourier sum of these masses differs from $\widehat\rho(k'\ell)$ up to convention by $O(k)$ uniformly by rounding. The latter is bounded away from zero by §9’s choice of test. There are at least $j/2$ such positive modes, so Parseval and the order just proved give
$$
 o(1)=\mathrm{Var}(v'\cdot X)\ge c(j/N)P_N(k)\ge c' r_N(k).
$$
For $\alpha<1$ apply the exact reciprocal identity of §10(c) and [#7988, Theorem 5](https://github.com/DavetheSlayer/physics-commons-solutions/blob/5fe359167a28c9bd31cdf2ec60f99158df9d9c59/pc-90877/proof.md). Neither the averaged estimate nor the duality is claimed as new.

The ring extension is periodic and does not resolve bounded spread. Formula (1) leaves the equality case open, and assumes nonnegative harmonics up to a common phase shift.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with Python 3 and the standard library. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The check tests selected steps only.
