# Fixed-energy stationarity for every bounded compactly supported density

**PC-14877 · partial result.** For the cubic tori of volume $n=L^3$, put
$$
 \Xi_E=\sum_j\delta_{n(\lambda_j-E)} .
$$
For **every** site law on the card and every fixed $\lambda>0$, at every fixed $E$, all subsequential point-process limits are stationary and simple. This holds also along varying centers in a compact interval. A fixed positive unfolding factor may be absorbed into the test. I give rates for densities vanishing at the ends of a box and a criterion for removing a Gaussian center average at the corresponding critical scale.

[Qian and Yu, #5494](https://github.com/OpenRSI-Foundation/physics-commons/issues/5494) proved stationarity for uniform disorder. Their [frozen-site observation](https://github.com/QingyunQian/OpenProblemHunter/blob/b0d9d91c05995995c4123582c1db9681a5131584/problems/PC-014877-result/proof.md) will be used below. Instead of a smooth near-translation of each sample, I approximate a translated **law** by changing its weight on its original support. This works even for densities supported on a positive-measure nowhere dense set.

The argument imposes a necessary property of a GOE limit. It gives neither a nonzero intensity nor the GOE identification or absolutely continuous spectrum. Compare [the random band matrix survey](https://arxiv.org/abs/1807.03031) and [the non-mean-field Gaussian setting](https://arxiv.org/abs/2507.20274). No universality theorem for a different ensemble is used here.

## 1. Quantitative bound

Write $p$ for the density of the actual diagonal $\lambda V_i$, $F$ for its cumulative distribution, and
$$
 \omega_p(t)=\sup_{|u|\le t}\|p(\cdot-u)-p\|_{L^1(dx)} .
$$
For a nonnegative $C_c^1$ test $f$, set $\Phi_n(E)=\mathbb E \exp[-\Xi_E f]$. For $h$ Lipschitz on $[0,1]$, $h(0)=h(1)=0$, $|s|\le1$, $|s|\,\|h'\|_\infty\le1/2$, I obtain
$$
 |\Phi_n(E-s)-\Phi_n(E)|\le C |s|
 \left[n\left(\omega_p(|s|)+\|p-h(F)\|_{L^1(dx)}\right)
             +\sqrt n\,\|h'\|_{L^2(0,1)}\right].                   \tag{1}
$$
The constant is uniform on compact energy sets and independent of $n,h,s$.

First, if the diagonal variables are independent with uniformly bounded densities and supports, and all except site $i$ remain random, then for bounded $I$ in a fixed compact interval
$$
 \mathbb E[\langle i,1_I(H)i\rangle\mid V_i]\le C |I|
$$
uniformly in the frozen value. Indeed at a neighbor $j$, an eigenvector at $u\in I$ satisfies $\psi_i=(u-\lambda V_j)\psi_j-\sum_{k\sim j,k\ne i}\psi_k$. Its squared modulus is bounded by a constant times the sum of squared moduli at those other sites. Sum over an eigenbasis in $I$. At each such other site, average over its own diagonal: the diagonal resolvent is $(v-b)^{-1}$ with $\operatorname{Im} b>0$ for upper half-plane spectral parameter. Integration of its imaginary part over $v$ gives $\pi$, so Stieltjes inversion bounds the mass by density supremum times interval length.

Consequently for two such product laws with individual distributions $P_i,Q_i$, the difference of the Laplace tests at fixed center is bounded by
$$
 C\sum_i W_1(P_i,Q_i).
$$
Replace one coordinate at a time. Holding its value at $v$, differentiate the trace test in this coordinate. Inside the exponential the derivative is $n\langle i,f'(n(H-E))i\rangle$ by polynomial approximation with derivatives and cyclicity. The frozen-site estimate on the support of $f'$ bounds the expected absolute derivative by a constant. The other coordinates keep their independent bounded laws. Integrate along the segment between coupled coordinate values, then minimize. This uses no density bound on the interpolated coordinate itself.

Compare translation by $s$ with the density $p_s(x)=p(x)(1-s h'(F(x)))$. Under $p(x)dx$, $F(x)$ is uniform, so the new density is normalized, is bounded by $3p/2$ and has cumulative distribution $F(x)-s h(F(x))$. The squared distance between the square roots of the two densities $p,p_s$ is at most $s^2\|h'\|_2^2$. Tensorizing the affinity and using Cauchy–Schwarz gives product total variation at most $\sqrt n|s|\|h'\|_2$. Meanwhile the distance $W_1$ from $p_s$ to the translated density is the integral of $|F(x-s)-F(x)+s h(F(x))|$. This one-dimensional identity follows by coupling the quantiles and integrating the absolute difference of half-line indicators. By translation continuity its value is at most $|s|(\omega_p(|s|)+\|p-h(F)\|_1)$. Translating all sites by $s$ shifts the observation center to $E-s$, proving (1).

## 2. Removing regularity assumptions on the density

For any $\epsilon>0$ there exists such an $h$ with $\|p-h(F)\|_1<\epsilon$. Restrict Lebesgue measure to the convex hull of the compact support. Any non-singleton level interval of $F$ has $p=0$ almost everywhere on it. There are at most countably many such intervals. On singleton fibers use the generalized inverse to write the Borel version of $p$ as a function of $F$. Set this function to zero at all non-singleton values and at 0 and 1. The resulting bounded function agrees with $p$ almost everywhere after composition with $F$. Approximate it in $L^1$ of the pushforward of restricted Lebesgue measure by smooth functions supported in $(0,1)$. This is possible by regularity of finite Borel measures, including the possible interior atoms from the gaps. Outside the hull both functions vanish.

Choose $s=y/n$ with bounded $y$, take $n\to\infty$ at fixed approximant and then $\epsilon\to0$ in (1). Translation continuity in $L^1$ gives the claimed asymptotic invariance. No regularity of $p$ at individual energies was assumed. The same argument by a diagonal choice permits some diverging range of $y$.

Tightness follows by ordinary one-site averaging. If $N_I$ counts eigenvalues in $I$, interlacing gives $N_I-1\le N_{I,i}$ for the minor with site $i$ deleted. Consequently
$$
 \mathbb E N_I(N_I-1)
 \le\sum_i\mathbb E\big[N_{I,i}\langle i,1_I(H)i\rangle\big]
 \le n(n-1)\|p\|_\infty^2|I|^2.
$$
The first averaging holds with the minor fixed. For open rescaled intervals this upper bound passes to limits by lower semicontinuity. Cover a compact set by $O(1/u)$ overlapping intervals of length $u$ to exclude multiple points. Laplace functionals on the stated tests determine the law by approximation and tightness, yielding stationarity.

## 3. Rates and a critical-scale averaging test

Take $p(x)=c_r(1-|x|/b)_+^r$ on $[-b,b]$, $r\ge0$, with $r=0$ the box law. Constants may depend on the fixed scale and exponent. For $0\le r<1$ put
$$
 w=n^{-1/(3+r)},\qquad H_n=n^{(1+r)/(3+r)} .
$$
Then $|\Phi_n(E-y/n)-\Phi_n(E)|\le C |y|/H_n$ for $|y|\le H_n$. For $r=1$ one can take $H_n=\sqrt{n/\log n}$, and for $r>1$, $H_n=\sqrt n$.

Indeed use $h(F(x))=p(x)\chi(x)$ with $\chi$ rising linearly from zero to one in a layer of width $w$ at each end and otherwise one. For $r\ge1$ take $w=n^{-1/4}$. On the interior
$$
 \|h'\|_2^2=\int\frac{|(p\chi)'|^2}{p}\,dx
 =\begin{cases}O(w^{r-1}) & r<1,\\ O(\log(1/w)) & r=1,\\ O(1)&r>1.\end{cases}
$$
These bounds follow by integrating the powers in the distance $z$ to an end: inside a layer the integrand is $O(z^r/w^2)$, outside it is $O(z^{r-2})$. Also $\|h'\|_\infty=O(1/w)$ and $\|p-h(F)\|_1=O(w^{r+1})$. Bounded variation gives $\omega_p(t)=O(t)$. Substitution into (1) proves the rates, recovering the box exponent in #5494.

For these rates, suppose for a fixed center $E$ and every real offset $b_0$ the random-center process at
$$
 E+(b_0+Z)H_n/n,\qquad Z\sim N(0,1)
$$
with independent $Z$ tends in law to one common process. Then the fixed-center process has the same limit. Indeed $u\mapsto\Phi_n(E+uH_n/n)$ is bounded and equicontinuous on each compact. For any locally uniform subsequential limit its convolution with the standard Gaussian is constant, by dominated convergence and the hypothesis. Subtract that constant. The Fourier transform in tempered distributions times a nowhere-zero Gaussian is zero. Testing against compactly supported smooth functions divided by the Gaussian forces the Fourier transform itself to vanish, so the subsequential limit is constant. Evaluate at zero and use tightness. The offset condition matters: averaging at the origin alone need not determine the unsmoothed value.

Run `python -I -B check.py` with NumPy and SciPy. It verifies a gapped two-box transport calculation and the conditioning identity for the elementary two-site model. These are finite checks of the method.
