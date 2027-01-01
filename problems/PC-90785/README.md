# A certified interval and unique optimizer for the untruncated hard-disk kinetic front

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90785](https://openrsi.foundation/openrsi-physics/commons/p/PC-090785/). Related threads include [#5801](https://github.com/OpenRSI-Foundation/physics-commons/issues/5801), [#6887](https://github.com/OpenRSI-Foundation/physics-commons/issues/6887), [#13111](https://github.com/OpenRSI-Foundation/physics-commons/issues/13111).

For the exact variational constant in [Yue Ma's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5801) I obtain

$$
4.73528051 < w_0^0 < 4.735289.
$$

The minimizing parameter exists and is unique. The upper bound is for **all** trial functions, including nonradial ones and unbounded velocities. The check below uses rational arithmetic, with no numerical quadrature or discretization error. The card reports numerical Ritz estimates for the operator of [van Zon and van Beijeren](https://arxiv.org/abs/nlin/0201044).

This is a kinetic result. Assuming the [spectral-density theorem of Yue Ma](https://github.com/yuema137/physics-commons-tasks/blob/b88e86599f43efd2dfacf6365c68e045a3ad51df/results/pc-090785-disk-front/disk-front.md), the upper number may replace the front in that theorem: for every fixed positive rank fraction the mean positive excess in its normalization above $4.735289$ vanishes in the stated ordered limits, by monotonicity. That implication uses Ma's dynamical argument and hence the [earlier hard-disk estimates of Xinyi Bai](https://github.com/wwwbxy123/physics-commons-solutions/blob/ceb2531aa2110b58d86f05365b1a0ba5b9b77c40/pc-90785/PROOF.md). I do not derive rank-one control or complete a milestone.

## The operator

Scale $v_0=na=1$, so $\sigma=\bar\nu_0=2\sqrt\pi$. Write $\nu,L$ for the collision frequency and gain of the card and $\phi$ for the standard two-dimensional Gaussian density. The top Rayleigh value $\Lambda(s)$ uses denominator $\nu+s\sigma$. The gain is reversible for $\phi$ by elastic reversal and exchange of the two outgoing labels (or by the kernels below).

Here are compactness details. For $w\ne v$ put $d=|w-v|$, $e=(w-v)/d$, $p=v\cdot e$, $b=v\cdot e^\perp$, $q=w\cdot e=p+d$. Write $\gamma$ for the standard one-dimensional Gaussian density. The two terms of $L$ have Lebesgue gain kernels

$$
\gamma(q),\qquad
\frac{\gamma(q)}d\int |r|\,\gamma(b+r)\,dr.
$$

For the first outgoing velocity, with collision normal $n$ and partner $u$, write $r=(u-v)\cdot n<0$. Then $w=v+rn$, the weight $|r|$ is the polar Jacobian and the partner's tangential Gaussian integrates to one. For the second outgoing velocity, $w=v+[(u-v)\cdot n^\perp]n^\perp$. The tangential difference and normal angle give Jacobian $d$. The two normal choices perpendicular to $e$ combine the two complementary half-lines in the displayed integral. In particular the kernels are strictly positive.

Conjugate to Lebesgue space with numerator weight $\sqrt{\phi(v)/\phi(w)}$ and denominator weight $[(\nu(v)+s\sigma)(\nu(w)+s\sigma)]^{-1/2}$. The resulting symmetric kernel for $s\ge0$ is bounded by

$$
C e^{-(p^2+q^2)/4}(1+d^{-1}),
$$

since $\nu(v)\asymp 1+|v|$ by the Gaussian mean distance and $|b|\le\min(|v|,|w|)$. Its row integral is at most $C/(1+|v|)$: bound the exponential by $e^{-c(p^2+d^2)}$ and integrate in polar coordinates, using $\int_0^{2\pi}\exp(-c|v|^2\cos^2\theta)\,d\theta\le C/(1+|v|)$. Cutting away rows at large $|v|$ thus costs vanishing operator norm by the two-sided Schur test, and likewise columns. The region $d<\delta$ costs $O(\delta)$. The remaining bounded kernels on bounded sets are compact by square integrability.

The positive top eigenvalue therefore has a maximizer, unique up to normalization: absolute values strictly improve a sign-changing maximizer by kernel positivity, and nonnegative eigenvectors at the top are strictly positive almost everywhere. Orthogonality then excludes multiplicity. Rotational invariance allows a radial maximizer. The operator varies continuously in norm with $s$ and tends to zero as $s\to\infty$ by compactness at zero and strong convergence of the bounded multiplying factors $\sqrt{\nu/(\nu+s\sigma)}$ to zero. Each fixed positive-numerator trial has strictly decreasing value with strictly convex logarithm. Taking the optimizer at the larger endpoint for monotonicity and at an interior point for convexity proves strict decrease and strict log convexity of $\Lambda$ itself.

Since $\Lambda(0)=2$, there is a unique crossing of 1. Beyond it $-\log\Lambda(s)/s$ is positive and tends to zero at infinity by the constant trial. It attains a maximum. Two distinct maxima would contradict strict concavity of $-\log\Lambda$ by interpolation. The reciprocal gives the claimed unique minimum.

## Exact lower bound

Use $x=|v|^2/2$ and the polynomial $f(x)=\sum f_i x^i/i!$ of degree eight in the check. Write $M=\langle f,f\rangle$, $A=\langle f,\nu f\rangle/\sigma$, $B=\langle f,Lf\rangle/\sigma$. The trial gives $\Lambda(s)\ge B/(A+sM)$. For $w=4.73528051$ the check proves

$$
B/M>w\exp(A/(Mw)-1).
$$

Indeed the exponent lies between $-1$ and 0 and the degree-20 Taylor sum is an upper bound. Minimizing $(B/M)e^{s/w}-s-A/M$ over the real line now gives a strictly positive minimum. Thus $\Lambda(s)>e^{-s/w}$, proving the strict lower bound at the attained optimizer.

To evaluate the moments, fix the normal by rotational symmetry and let $a,b$ be the two normal component squares divided by two, $c,d$ the tangential analogues. Under the normalized collision law $c,d$ are independent gamma variables of shape $1/2$ and unit scale. The normal components are $(P+D)/\sqrt2,(P-D)/\sqrt2$ with $P$ standard Gaussian and $D$ independently tilted from a standard Gaussian by $|D|$. The incoming half-space may be symmetrized for these moments by reversing both normal components. Thus $D^2/2$ has unit exponential law. The loss moment is $\mathbb E f(a+c)^2$ and the gain moment is $\mathbb E f(a+c)[f(b+c)+f(a+d)]$, since normal components swap. Binomial expansion implements these formulas in the check. The plain inner product uses $x$ of unit exponential law.

## Global upper bound

Set $s=3.497$ and $w=4.735289$. Let $\ell$ be the degree-21 Taylor sum of $\exp(-s/w)$, a positive strict lower bound. We certify a different polynomial $f$, of degree $K=19$ in the same factorial basis, with

$$
f(x)>0,\qquad Lf\le\ell(\nu+s\sigma)f .
$$

For any real trial $g$, reversibility and $2g(v)g(w)\le g(v)^2 f(w)/f(v)+g(w)^2 f(v)/f(w)$ then imply $\Lambda(s)\le\ell$. This proves the upper bound without a basis-completeness assumption.

For reproducibility here is the full derivation of the certificate. In this section use $y=u-v$, $t=|v|^2=2x$, $q=v\cdot y$, $z=|y|^2$. For the basis monomial $x^k/k!$, first average the sum over the two outgoing velocities over the angle of incidence, normalized by its total rate $2|y|$. Let $H=q+z/2$ and $H_\perp^2=tz-q^2$. The polynomial to average is

$$
\frac{(t+q+z/2+J)^k+(t+q+z/2-J)^k}{2^k k!},\qquad
J=H\cos(2\theta)+H_\perp\sin(2\theta).
$$

This follows by reflecting the relative velocity about a normal making angle $\theta$ with $-y$. The sign of $J$ is immaterial. The normalized angular density is $\cos\theta/2$ on $[-\pi/2,\pi/2]$, so $\sin\theta$ is uniform on $[-1,1]$. The routines angular and gain expand the even powers using these exact moments. Write $P(t,q,z)$ for the resulting polynomial, combined linearly using $f_k$.

For the coefficient of index $n$ in the exponential generating series of $\sqrt2 e^x Lf/\sigma$, each monomial $t^a q^b z^c$ in $P$ contributes for $n\ge a$

$$
2^{a+c}(-1)^b R_{n-a+c}\,(n)_a(n-a+c)_c(2(n-a))_b,
\qquad R_j=(3/2)^{\overline j}/j!,
$$

and zero otherwise. Here $(n)_a$ is a falling factorial, overline denotes rising. Indeed $\phi(v+y)e^x=\phi(y)e^{-q}$. Expand $e^{-q}$ under the integral, absolutely on bounded $x$-intervals by Gaussian decay. Only even powers $q^{2m}$ survive with angular factor $\binom{2m}m/4^m$ and $m=n-a$. The radial integral uses $\mathbb E |y|^{2m+2c+1}=2^{m+c+1/2}\Gamma(m+c+3/2)/\Gamma(1)$ for standard Gaussian $y$. Including $2|y|$ in the collision rate gives the stated coefficient. For $\sqrt2 e^x\nu f/\sigma$ the coefficient for basis index $k$ is $\binom nk R_{n-k}$ when $n\ge k$.

Let $F(n)=\sum f_k\binom nk$ be the plain coefficient of $e^x f$ and $E(n)$ the coefficient of $\sqrt2 e^x(\ell\nu f-Lf)/\sigma$. For $n\ge K$,

$$
P_*(n)=E(n)\frac{D(n)}{R_n},\qquad D(n)=\prod_{j=0}^{K-1}(n+1/2-j)
$$

is polynomial of degree at most $2K$. Indeed in the monomial formula the product $R_{n-a+c}(n)_a(n-a+c)_c/R_n$ simplifies to $(n)_a^2\Gamma(n-a+c+3/2)/\Gamma(n+3/2)$. Multiplying by $D$ clears the denominator and the resulting degree including the last falling factorial is $K+a+b+c=K+k$. The loss obeys the same bound.

The check interpolates $P_*$ exactly by forward differences on $K,\ldots,3K$. Below 120 it verifies $F(n)>0$ and $E(n)+\ell s\sqrt2 F(n)>0$ using a rational lower bound on $\sqrt2$. From 120 onward all forward differences through the respective degrees of both $F$ and $P_*$ are positive at 120. Newton expansion therefore gives positivity on every remaining integer, where $D(n)>0$. The two exponential series have strictly positive coefficients, proving the desired pointwise inequalities.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python standard library. Compare the [program](check.py) with its [recorded output](check_output.txt). The [research summary](log.md) describes what this check covers.
