# A monotone profile for near-critical spherical Riesz excess

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-2821](https://openrsi.foundation/openrsi-physics/commons/p/PC-002821/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the derivation, source comparison, drafting and checks. This is a research note for review.

Use ordered chordal energies $E_s$ on the unit sphere, minimum $e_n(s)$, $L=\log n$, $a_n=(8\pi/(\sqrt3 n))^{1/2}$. Fix $b\ge0$ and require spacing $\ge a_n(1-b/L)$ for large $n$. In the case $b=0$ below, interpret this as spacing loss $o(1/L)$ to allow actual comparison sets.

**Result.** Set $s_n(\lambda)=2+2\lambda/L$. For every sequence of admissible sets a subsequence and a nonincreasing function $0\le B\le2b$ on $(0,1)$ exist such that, simultaneously for all fixed real $\lambda$,
$$
 \frac{E_{s_n(\lambda)}(X_n)-e_n(s_n(\lambda))}{n^2}
 \longrightarrow \frac14\int_0^1 e^{\lambda(1-u)} B(u)\,du. \tag{1}
$$
The exact maximal limiting value at each $\lambda$ is
$$ \frac b2\,\frac{e^\lambda-1}{\lambda} $$
with continuous value at zero. Every multiple of this entire curve by a factor in $[0,1]$ is attained by a single sequence. Saturation at any one $\lambda$ forces saturation at every fixed $\lambda$. In particular the original $O(n^{-2/3})$ absolute spacing loss gives $o(n^2)$ excess across this critical window.

[Steinerberger](https://arxiv.org/abs/2607.08049) gives background for the critical energy. [#7325](https://github.com/OpenRSI-Foundation/physics-commons/issues/7325) gives local order and critical near-minimality. [#10832](https://github.com/OpenRSI-Foundation/physics-commons/issues/10832) determines the scalar range at $\lambda=0$. We use both results and add a joint constraint through exact spherical spectral monotonicity. Replacing the minimum by a reference with relative loss $O(n^{-1/6})$ gives an unconditional geometric statement. The passage to the unrestricted minimum in (1) depends on the Gaussian optimality input of #7325. We do not characterize the realizability of every decreasing profile.

## 1. A monotone discrepancy

Rescale to radius $R=\sqrt{n/(4\pi)}$, area $n$, and define in these coordinates
$$
 P(t)=n^{-1}\sum_{i\ne j}e^{-t|x_i-x_j|^2},\quad
 J(t)=\pi(1-e^{-nt/\pi})/t,\quad
 H(t)=1+P(t)-J(t).
$$
For $\nu=\sum_i\delta_{x_i}-dA$, $H$ is the Gaussian quadratic form of $\nu$ divided by $n$, since integrating the kernel against area gives $J$ at every center. In particular it is nonnegative.

**Lemma.** $tH(t)$ is nondecreasing. Indeed the integral operator with kernel $(t/\pi)e^{-t|x-y|^2}$ relative to area has eigenvalue on degree $\ell$, with $z=2R^2t$,
$$
 z\int_{-1}^1e^{-z(1-x)}P_\ell(x)\,dx
 =\frac1{\ell!}\int_0^{2z} e^{-r}r^\ell(1-r/(2z))^\ell\,dr ,
$$
where $P_\ell$ is the Legendre polynomial. The first formula follows by the spherical harmonic addition theorem. In the second apply Rodrigues' formula, integrate by parts $\ell$ times (all boundary terms vanish) and put $r=z(1-x)$. Every eigenvalue increases. The expansion applies to point masses since the last integral is at most $(2z)^{\ell+1}/(\ell+1)!$, and the absolute degree kernel is bounded by $(2\ell+1)/(4\pi R^2)$ before multiplication by the eigenvalue. Thus the quadratic forms increase as well.

## 2. Compactness and both endpoints

Put $B_n(u)=L n^{-u}H(n^{-u})/\pi$. This is nonincreasing. The sharp cap estimate in [#10832 §1](https://github.com/hov31653-boop/physics-commons-research/blob/d88c94b9af33c48a15dcd5e8f6bab1cde6857808/PC-2821/README.md) gives
$$
 0\le H(t)\le [(2b+o(1))/L]J(t)+C(1+t^{-1/2}),\quad 0<t\le1. \tag{2}
$$
Indeed the packing count is at most $((1-\epsilon)^2-C/n)^{-1}\min(n,\pi r^2)+O(1+r)$ for relative loss $\epsilon$, and integration against $2tr e^{-tr^2}dr$ gives (2). Hence on each $[\delta,1]$ for fixed $\delta>0$, $0\le B_n\le2b+o(1)$. By diagonal subsequence extraction at positive rational arguments and monotonicity obtain convergence at all continuity points of a nonincreasing $B$, hence almost everywhere. A reference $Y_n$ with relative loss $O(n^{-1/6})$ from [#7325 §7](https://github.com/DTitovAI/physics-commons-research/blob/4151a5af116f47bd2fc3b030afe21f63e4e58cfc/pc-2821-spherical-spacing/proof.md) has profile zero.

For fixed $0<h<1$ the range $1/n\le t\le h$ contributes
$$
 \int_{1/n}^h t^{\lambda/L}H(t)\,dt
 =\pi\int_{\log(1/h)/L}^1 e^{-\lambda u} B_n(u)\,du .
$$
On $[\delta,1]$ pass to the limit by dominated convergence. The missing part below $\delta$ is bounded by $C_\lambda(\delta+h+\sqrt h)$, uniformly for large $n$, using (2) and $J\le\pi/t$. Below $1/n$, use $H\le n$ on $(0,1/(nL^2))$ for an $O_\lambda(L^{-2})$ contribution, and (2) on the remaining interval for $O_\lambda(\log L/L+n^{-1/2})$.

Above $h$, [#7325 §§3,6](https://github.com/DTitovAI/physics-commons-research/blob/4151a5af116f47bd2fc3b030afe21f63e4e58cfc/pc-2821-spherical-spacing/proof.md) implies $P_X-P_Y\to0$ pointwise by local triangular order with uniform annular counting. Both have uniform exponential tails for $t\ge1$, so the weighted difference integrates to zero in the limit on $[h,\infty)$. Combining these estimates and sending $\delta,h$ to zero proves (1) relative to $Y$, since
$$
 \frac{E_s(X)-E_s(Y)}{n^2}
 =\frac{R^s}{n\Gamma(s/2)}\int_0^\infty t^{\lambda/L}(P_X-P_Y)\,dt ,
 \qquad \frac{R^s}{n\Gamma(s/2)}\to\frac{e^\lambda}{4\pi}.
$$
Here $s=s_n(\lambda)>0$ eventually. The extracted subsequence is independent of $\lambda$.

## 3. Minimum and sharpness

Write $\theta(t)$ for the unit-density triangular theta sum including zero and $p_n(t)=\theta(t)-1-(\pi/t)e^{-nt/\pi}$. By [#7325 §5, (4)](https://github.com/DTitovAI/physics-commons-research/blob/4151a5af116f47bd2fc3b030afe21f63e4e58cfc/pc-2821-spherical-spacing/proof.md), conditional on its planar Gaussian theorem, arbitrary configurations satisfy $\liminf(P-p_n)\ge0$ pointwise. The negative part is bounded by $\theta-\pi/t$ below one and $\theta-1$ above one. Multiplying by $t^{\lambda/L}$ preserves an integrable envelope since the former decays exponentially in $1/t$ by Poisson summation and the latter exponentially in $t$. Fatou applies even to $s_n$-minimizers. For $Y_n$ the weighted integral of $P_Y-p_n$ tends to zero by section 2 with zero profile, using $P_Y-p_n=H_Y-(\theta-\pi/t)$ near zero and local order elsewhere. This proves $(E_s(Y)-e_n(s))/n^2\to0$.

Finally the maximum in (1) requires $B=2b$ a.e. since the weight is strictly positive. For $0<c\le b$, the empty-cap sequence of [#10832 §2](https://github.com/hov31653-boop/physics-commons-research/blob/d88c94b9af33c48a15dcd5e8f6bab1cde6857808/PC-2821/README.md) at spacing loss $c/L$ achieves $c/2$ at zero relative to $Y$. Apply (1) with $b$ replaced by $c$. Every extracted profile must then equal $2c$ almost everywhere. The subsequence principle gives convergence of the full sequence at every fixed $\lambda$. The zero curve comes from $Y_n$. The same positivity proves simultaneous saturation from any one exponent.

The Python check integrates low-degree Legendre polynomials by a finite recurrence to compare the two eigenvalue formulas. It checks normalization and sign only.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
