# PC-16126 · When the density becomes accurate and what the camera misses

**Partial answer for an impenetrable Lieb–Liniger gas.** I compute the error of the rapidity-band GHD prediction for a Gaussian-resolution density image after a phase grating in a harmonic trap. For the parameters below, the earliest time after which the entire image stays accurate to 1% of the initial peak through the first quarter period lies **between 0.711 and 0.712** in the weak-trap limit. Accuracy fails again near the next half period. At the quarter period the mean density error is exponentially small while a connected covariance of two widely separated image cells remains larger than $0.096$ in magnitude in the normalization below.

## Preparation, observable and comparison

Take $\hbar=m=1$, oscillator frequency $\omega$, rapidity width $s>0$, cloud size $R=s/\omega$, and $sR>1/2$. Use the Tonks–Girardeau limit. In each ordered position sector the Bose–Fermi sign map converts the hard contact condition to free fermions and preserves every density measurement. Prepare a gauge-invariant quasifree fermionic state with correlation kernel
$$
 G_0(x,y)=n_0\exp[-(x+y)^2/(8R^2)-s^2(x-y)^2/2],
 \qquad n_0=\nu s/\sqrt{2\pi},\quad 0<\nu<1.
$$
This is a stationary nonuniform finite-entropy preparation. The kernel is positive because it factors into two Gaussian envelopes times a positive-definite Gaussian of the difference with squared width parameter $s^2-1/(4R^2)$. Both its row and column absolute integrals are bounded by $\nu$, so it is a positive contraction, with finite trace $\nu sR$. Its Wigner occupation is $\nu e^{-x^2/(2R^2)-p^2/(2s^2)}$, invariant under the oscillator rotation. The commutator with a quadratic Hamiltonian acts exactly by classical transport on Wigner functions, as follows by subtracting the Schrödinger equations on the two arguments. The mean oscillator energy is finite for each fixed trap frequency by Gaussian integration, hence the entropy is finite by comparison with a finite-temperature free Fermi gas in the same trap. This state need not be a Gibbs state.

Multiply each particle wave function instantaneously by
$$
 e^{-iA\cos(Kx)}=\sum_{n\in\mathbb Z} b_n e^{inKx},
 \qquad b_n=(-i)^n J_n(A),\qquad K>0 .
$$
The band-diagonal GHD input drops the cross terms, giving the positive sum of the initial Wigner occupation translated in $p$ by $nK$ with weights $|b_n|^2$. These weights sum to one. In the hard-core limit the force is $-\omega^2 x$ and the velocity is $p$, so advecting this distribution means oscillator rotation. This is an explicit choice of local rapidity data. No assumption of prior thermalization is needed.

Convolve the position density with a normalized Gaussian of standard deviation $\sigma>0$. Put
$$
 c=\cos(\omega t),\quad D=\sin(\omega t)/\omega,\quad B=KD,\quad
 S^2=R^2+\sigma^2,\quad r=R^2/S^2 .
$$
Normalize the image by its initial smoothed peak $n_0\sqrt r$. The GHD image is
$$
 P(x,t)=\sum_n |b_n|^2 e^{-(x-n B)^2/(2 S^2)}.
$$
Let $E_\omega(t)$ be the supremum over the entire line of the absolute error of this normalized image. Use a last-exit time through the first quarter period,
$$
 w_\omega(\epsilon)=\inf\{u\ge0:E_\omega(t)\le\epsilon
 \text{ for every }u\le t\le \pi/(2\omega)\}
$$
with $0\le u\le\pi/(2\omega)$ and the empty-set value infinity. It avoids counting a short accidental agreement as onset.

## Exact error and resolution

The evolved single-band displacement acts on a function $\psi$ by
$$
 e^{inKc(x-nB/2)}\psi(x-nB)
$$
because conjugation by oscillator evolution takes the kick coordinate to $cx-Dp$. Since the underlying kernel is stationary, apply these displacements on both arguments of $G_0$ and sum with coefficients $b_n b_m^*$. At equal coordinates the phase is $d K c(x-aB)$ where $d=n-m$, $a=(n+m)/2$. The kernel contributes $n_0 e^{-(x-aB)^2/(2R^2)-s^2 d^2 B^2/2}$. Completing the square in the camera convolution gives the exact signed image error
$$
 \sum_{n\ne m} b_n b_m^*
 e^{-d^2 q}\, e^{-(x-aB)^2/(2S^2)}
 e^{idKcr(x-aB)},\qquad
 q=\tfrac12 K^2(s^2 D^2+\sigma^2 r c^2).
 \tag{1}
$$
The first contribution to $q$ is dephasing from the rapidity spread. The second is loss of contrast at the chosen spatial resolution. Since $\sum_m|b_{m+d} b_m|\le1$,
$$
 E_\omega(t)\le 2\sum_{d\ge1}e^{-d^2q}\le\frac{2e^{-q}}{1-e^{-3q}} . \tag{2}
$$
The minimum $q$ is $K^2\sigma^2 r/2$. If (2) there is below tolerance, the camera agrees with the band prediction from the start. Otherwise (2) still gives an explicit sufficient time interval. For fixed parameters and fixed time $u$ as $\omega\to0$, the exact sharp limiting error is
$$
 E(u)=\max_{\phi\in[0,2\pi]}
 \left|2\sum_{d\ge1}(-1)^d J_d(2A\sin(d K^2 u/2))
 e^{-d^2 K^2(s^2u^2+\sigma^2)/2}\cos(d\phi)\right| .
 \tag{3}
$$

Indeed on any bounded time interval replace each shifted envelope in (1) by $e^{-x^2/(2S^2)}$ with uniform $O(1/R)$ error after summation, by the Gaussian derivative bound and summability of the Fourier coefficients with polynomial weights. Keep $\phi=Kcr x$ exact. The remaining coefficients converge uniformly to those obtained with $c,r=1$ and $D=u$. For fixed $d$, the sum $\sum_m b_{m+d} b_m^* e^{-id(m+d/2)K^2u}$ is the $d$th Fourier coefficient of the product of the phase grating shifted by $-dK^2u/2$ with the conjugate shifted by $+dK^2u/2$. This product is $\exp[-2i A\sin\phi\sin(dK^2u/2)]$. The coefficients for opposite indices coincide and are real. Every maximizing phase can be attained with bounded $x$ where the common envelope tends to one. This proves (3) uniformly on compact time intervals.

On $0\le t\le\pi/(2\omega)$ one has $D\ge 2t/\pi$. Thus (2) controls the tail uniformly, and the last-exit rule can be applied to (3) at continuity thresholds. More precisely define $w(\epsilon)$ by the same rule with $E$ and upper endpoint infinity. For $0<\delta<\epsilon$,
$$
 w(\epsilon+\delta)\le\liminf_{\omega\to0}w_\omega(\epsilon)
 \le\limsup_{\omega\to0}w_\omega(\epsilon)\le w(\epsilon-\delta).
$$
For fixed nonzero $A$ and $\epsilon\downarrow0$,
$$
 w(\epsilon)=\frac{\sqrt{2\log(1/\epsilon)-K^2\sigma^2}}{K s}+O(1).
$$
The upper bound follows from (2). For the lower bound choose one phase of $K^2u/2$ where $|J_1(2A\sin(K^2u/2))|$ is strictly positive. It repeats at bounded time spacings and the absolute first Fourier coefficient is a lower bound on (3). This gives the lower bound by selecting the last such time strictly before its coefficient drops below tolerance. The order of limits matters. At any fixed trap frequency the exact density and the prediction repeat every half period by parity and oscillator evolution (the initial state and the phase grating are both invariant under spatial reflection). The argument for (3) applies at a fixed signed time relative to each recurrence.

## A bracket for the onset

Take $A=1$, $K=4$, $s=1$, $\sigma=1/4$, $\epsilon=0.01$. Now $q_\infty=8u^2+1/2$. The contribution of $d\ge2$ to (3) is bounded by $2e^{-4q_\infty}/(1-e^{-5q_\infty})$. At $u=0.711$ the first cosine amplitude minus this bound exceeds $0.0101$. At $0.712$ its sum with the bound is below $0.00995$. Up to $0.780$ from this latter point the first amplitude is decreasing, since $|\sin(8u)|$ decreases from below $0.57$ and $J_1(x)$ increases on $[0,1.14]$. For example the differentiated alternating series gives $J_1'(x)\ge1/2-3x^2/16>0$ there. Beyond $0.780$ the limiting bound (2) is below $0.0094$. These checks give strict margins. By compact convergence and the uniform tail bound, for all sufficiently small $\omega$ the last exit through the quarter period lies in $(0.711,0.712)$, with the strict upper endpoint following by continuity. The rational arithmetic test in [check.py](check.py) bounds the trigonometric and exponential Taylor remainders by $6^{51}/51!$ and the Bessel error by $1/(11!\,12!)$ before propagating tolerances.

## Correlated cells despite accurate density

At the quarter period $c=0$, $B=K/\omega$, so (2) is exponentially small in $1/\omega^2$. Consider densities averaged with the same Gaussian resolution at $B$ and 0. Compare to the quasifree state having the band-diagonal kernel used for the GHD mean. The following refers to that explicit closure for correlations. Prediction of the density alone does not specify a joint measurement law.

For real offsets $v,w$ fixed as $\omega\to0$, the full fermionic kernel satisfies
$$
 \frac{G_t(B+v,w)}{n_0}\ \longrightarrow\
 e^{-s^2(v-w)^2/2}\Lambda,\qquad
 \Lambda=\sum_m b_{m+1}b_m^* e^{-m^2 K^2/(2s^2)} .
$$
Indeed only the displaced copies with $n=m+1$ avoid Gaussian suppression in the difference coordinate. The sum is dominated by $(\sum_n|b_n|)^2$. For the diagonal closure the limit is zero. Wick expansion of densities gives the negative squared modulus of this kernel plus the contact term, whose Gaussian convolution vanishes at this separation. Integrating over two independent Gaussian offsets gives
$$
 \lim_{\omega\to0}\frac{\operatorname{Cov}(n_\sigma(B),n_\sigma(0))}{n_0^2}
 =-\frac{|\Lambda|^2}{\sqrt{1+4s^2\sigma^2}}.
$$
For the example, $|\Lambda|\ge J_1(1)J_0(1)-e^{-8}>(7/16)(3/4)-0.00034$ by the alternating series and Cauchy–Schwarz on the rest. The limiting magnitude exceeds $0.096$. This is one failure of inferring full loss of coherence from prethermal agreement of a one-point observable. It does not require a residual finite interaction or a thermalization time.

## Checks and relation to previous work

Run `python -B -I -X utf8 check.py` with Python, NumPy and SciPy. Besides the bracket, the script checks (1) against direct quadrature of the oscillator characteristic function. In the latter, for Fourier variable $k$ the initial arguments at midpoint $X$ are $X\mp kD/2$, so the pulse phase is $-2A\sin(KX)\sin(KkD/2)$. This calculation uses no Bessel expansion. See the [output](check_output.txt).

[Van den Berg et al.](https://arxiv.org/pdf/1507.06339) give exact harmonic propagation for kicked Tonks gases. [Zhang et al.](https://arxiv.org/pdf/2405.20376) discuss preparations and hydrodynamization scales, and [Leiberton and Rigol](https://arxiv.org/pdf/2608.16980) address finite-temperature damping. The [GHD review](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/322160147/PhysRevX.15.010501.pdf) sets the broader onset question. The additions here are a sharp whole-image criterion at specified resolution for this stationary Gaussian preparation and a simultaneous, explicit inter-cell discrepancy. Neither a finite-coupling onset nor a criterion for arbitrary initial rapidity data follows.
