# Uphill delay at large force with slowly or comparably rotating propulsion

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-91548](https://openrsi.foundation/openrsi-physics/commons/p/PC-091548/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the analysis, comparisons, writing and checks.

I consider the unweighted conditional means in [PC-91548, #15652](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652). The force $f$ is positive, the active drift is $-U\cos\theta$, the translational diffusivity is one and the angular diffusivity is $\nu$. Initial angles are uniform. The following two regimes give strict ordering for sufficiently large force.

* For fixed $U>0$ and $\nu/f\to b$ with $0\le b<\infty$, let $C_s=\cos\theta_s$ on the stationary circle at diffusivity $b$ and $J=\int_0^1 C_s\,ds$. Then
$$
 f^2(m_--m_+)\longrightarrow
 U\,\frac{\mathbb E[(2C_1-J)e^{UJ}]}{\mathbb E e^{UJ}}>0. \tag{1}
$$
* Put $d=f-U$. Suppose $d\to\infty$, $U/d\ge\eta>0$, $\log(1+U/d)=o(d)$ and $\nu U=o(d^3)$. Then
$$
 \log\Pr(X_T=-1)\sim-d,\qquad d m_-\to1,\qquad
 d m_+\le(1+2U/d)^{-1/2}+o(1). \tag{2}
$$
Thus the result also permits a growing ratio $U/d$. For fixed $\nu$ this goes to the force-dominated side of the layer treated by [Zhang and Cui](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md).

[Qian #15792](https://github.com/OpenRSI-Foundation/physics-commons/issues/15792) established the fast-rotation expansion for bounded force. [#15803](https://github.com/OpenRSI-Foundation/physics-commons/issues/15803) covers both parameters up to any fixed multiple of $\sqrt\nu$. The proof of (1) uses the angular log concavity from [its extension §1](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91548/extension.md) in a finite-time form. See [Tasinkevych, Le and Ryabov](https://arxiv.org/abs/2609.27425) for context on path reweighting. These results leave the unrestricted question open.

## The rare sign when propulsion stays fixed

Use time $s=f t$, noise strength $\epsilon=\sqrt{2/f}$ and angular process at rate $b_f=\nu/f$. For the uphill calculation use $Y=-X$ and start under the reference law $Y_s=s+\epsilon B_s$, independently of the angles. Write $S$ for its first exit time and $E$ for exit at $+1$. Under the physical law $Y$ would have drift $-1+U C_s/f$. The stopped Gaussian change of drift on $E$ has density
$$
 e^{-f}W,\qquad
 W=\exp\left(U\int_0^S C_s ds+\frac{U\epsilon}2\int_0^S C_s dB_s
             -\frac{U^2\epsilon^2}8\int_0^S C_s^2 ds\right).
$$
Indeed first reverse the unit drift, at cost $e^{-2Y_S/\epsilon^2}$, and then add the angular term. Localization at finite times followed by monotone convergence justifies the stopped likelihood. In this section $C$ inside estimates prior to passage to the limit uses $b_f$.

Under the reference law, $\Pr(E^c)\le e^{-f}$, and $\Pr(S>t)\le\Pr(t+\epsilon B_t\le1)$ for $t>1$. Thus all fixed exponential moments are bounded for sufficiently large $f$, and $S-1=-\epsilon B_S-2{\bf1}_{E^c}=O_{L^p}(\epsilon)$ for every fixed finite $p$, by Brownian moment estimates at stopping times. The same estimates give $(S-1)/\epsilon\to -B_1$ in each finite $L^p$. The stochastic integrals with integrand $C$ have bounded fixed exponential moments by the exponential martingale inequality and the exponential bounds on $S$ (apply Cauchy–Schwarz to the exponential with twice the parameter).

Put $J_f=\int_0^1 C_s ds$. In $L^2$,
$$
 W=e^{U J_f}\left(1+U C_1(S-1)+\frac{U\epsilon}2\int_0^1 C_s dB_s\right)+o(\epsilon).
$$
Indeed the integral of $C_s-C_1$ between $1$ and $S$ is $o(\epsilon)$ in every finite moment by uniform continuity in probability near one for the bounded rates $b_f$ and Hölder. The increment of the stochastic integral is $O_{L^4}(\sqrt\epsilon)$ by its bounded integrand. The exponential remainder is controlled by the preceding exponential bounds and the $O(\epsilon)$ moment bound on the increment in its exponent.

In $\mathbb E[(S-1)W]$ the zeroth term factors by independence and is exponentially small since $\mathbb E(S-1)=-2\Pr(E^c)$. In the next two terms use $\mathbb E B_1^2=1$ and $\mathbb E[B_1\int_0^1 C_s dB_s\mid C]=J_f$. The restriction to $E$ costs an exponentially small error. Dividing by $\mathbb E[{\bf1}_E W]$ gives the right side of (1) for $f^2(m_--1/f)$ as $b_f\to b$. For downhill exit take $Y=X$ under the same reference law. The likelihood then has only the last two terms of the exponent of $W$, with the stochastic term negated. Its covariance contribution at order $\epsilon^2$ vanishes since $\mathbb E J_f=0$. This gives $f^2(m_+-1/f)\to0$.

## A strict finite-time inequality

At $b=0$, $C_1=J$ and the weighted mean is positive by symmetry. For $b>0$, write $P_s=e^{s(b\partial_\theta^2+U x)}1$, $x=\cos\theta$, $a=1-x^2$, and use angle averages $\langle\cdot\rangle$. Let $Z=\langle P_1\rangle$, $L=U\langle x P_1\rangle/Z$. For $0<s<1$, $t=1-s$, self-adjointness gives
$$
 L=U\frac{\langle xP_sP_t\rangle}{Z}
     -b\frac{\langle a P'_s P'_t\rangle}{Z},
 \qquad L=\frac{\langle P_t \,\partial_s P_s\rangle}{Z}
$$
where primes differentiate in $x$. We show the subtracted term is strictly smaller than $L$. Integrating in $s$ then proves $U\mathbb E[J e^{UJ}]/Z<2L$ by Feynman–Kac and time reversal.

Let $r_s=(\log P_s)'$ and $g_s=\partial_s\log P_s$. The finite-time log concavity argument from #15803 shows $r_s$ is nonincreasing in $x$ (rescale time by $b$). Also $g_s$ increases in $x$. Indeed
$$
 \partial_s g_s=b\{a g_s''+(2a r_s-x)g_s'\},\qquad g_0=Ux.
$$
The derivative solves a scalar parabolic equation whose first-order coefficient is $b(2a r_s-3x)$, inward at both endpoints. The bounded zeroth-order coefficient can be removed for the minimum principle by an exponential factor. The initial derivative is positive, so $g_s'\ge0$, and $r_s=\int_0^s g_q'\,dq>0$. All derivatives used are continuous at the endpoints by smooth even heat evolution. Consequently
$$
 b\langle a r_s^2\rangle=\langle g_s\rangle
 \le \langle P_sP_t g_s\rangle/Z=L.
$$
The identity follows by integrating the equation for $\log P_s$ and the inequality by co-monotonicity. By opposite monotonicity with respect to the measure weighted by $a$,
$$
 b\frac{\langle a P'_s P'_t\rangle}{Z}
 \le b\langle a r_s r_t\rangle\frac{\langle aP_sP_t\rangle}{Z\langle a\rangle}
 < L.
$$
For the last inequality apply Cauchy–Schwarz and note $\langle\cos(2\theta)P_sP_t\rangle>0$. In the Fourier basis the heat semigroup is positive diagonal and the potential connects adjacent modes with strictly positive weight. Iterating Duhamel's formula from the constant mode gives strictly positive Fourier coefficients at each positive time. This proves (1).

## A drift gap and strong active motion

For (2), compare to $dt+\sqrt2 B_t$ with constant drift $d$. An uphill exit by the active particle at any time implies the comparison path has reached $-1$ by then. Its all-time hitting probability is $e^{-d}$ by drift reversal. In the other direction fix $0<\delta<1$. With angular distance from zero bounded by $h=\min(1,\sqrt{2\delta d/U})$ through time $2/d$, the active drift is at most $(1+\delta)d$. The probability of this angular event is at least $C h e^{-C'\nu/(dh^2)}=e^{-o(d)}$ in logarithmic order, by starting inside the middle half and using the positive first Dirichlet eigenfunction on $(-h,h)$. Independently the comparison drift $(1+\delta)d$ exits uphill by that time with probability $(1-o(1))e^{-(1+\delta)d}$ by reversal. This forces active uphill exit. Sending $\delta$ to zero gives the logarithmic assertion.

For $s<1$ fixed, the probability of uphill exit by time $s/d$ is bounded by $e^{-d}$ times the probability that the reversed drift hits before $s/d$, at most $2\exp[-d(1-s)^2/(4s)]$ by reflection. For $s>1$, uphill exit after $s/d$ requires the lower comparison path to visit $(-\infty,-1]$ sometime after $s/d$. Conditioning on its Gaussian position at $s/d$ and using the probability of an eventual hit gives the bound
$$
 \Phi\left(-(s+1)\sqrt{d/(2s)}\right)
 +e^{-d}\Phi\left(-(s-1)\sqrt{d/(2s)}\right)
 \le 2e^{-d}e^{-d(s-1)^2/(4s)}
$$
with $\Phi$ the standard normal cdf. The normalized tails prove convergence in conditional mean to one, using the exponential decay in $ds$ for $s\ge 2$.

For downhill exit, write $b(\theta)=f-U\cos\theta\ge d$ and let $\tau$ be the time for the integrated drift alone to reach one. For either actual exit sign, $T\le \tau+\sqrt2 |B_T|/d$. The upper drift comparison on the hitting time of $+1$ gives $\mathbb E T\le1/d$, so $\mathbb E T\le\mathbb E\tau+O(d^{-3/2})$. In the integrated-distance clock the angle has generator $(\nu/b)\partial_\theta^2$, reversible with probability measure $b\,d\theta/(2\pi f)$. Relative to this measure the initial density is $f/b$. Hence the expected reciprocal speed at distance $y$ is $f\langle b^{-1},P_y b^{-1}\rangle_{\rm rev}$ with $P_y$ the clock semigroup. By contraction this is bounded by its initial value $\langle b^{-1}\rangle=1/\sqrt{d(d+2U)}$. Integrate to distance one and divide by the downhill probability tending to one to obtain (2).

The check tests the sign of the finite-time coefficient with a truncated Fourier matrix and the deterministic angular bound by quadrature. It supplies no infinite-dimensional certificate.
