# PC-15731 · Testing a low-frequency resonance in a swept droplet array

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015731/) · [Research log](log.md) · [Checks](check.py) · [Output](check_output.txt)

**Partial result.** For the parameters and units printed in [Brakensiek, Bougas and Mistakidis, arXiv:2603.29203v1](https://arxiv.org/html/2603.29203v1), there are two constraints on interpreting the velocity and height scans.

1. In the closed continuum eGPE, starting with the ground-state energy bound below and including the continuing Gaussian sweep, the normalized axial center of mass $X$ must satisfy
$$
 |X(2250)+X(2276.315789\ldots)|<0.17\ \mu{\rm m}
$$
at $v=3.01\ \mu{\rm m}/{\rm ms}$, $V_0=10\hbar\omega_x$. Times are in ms. The gold trace in [Fig. 5(a), p. 6](https://arxiv.org/pdf/2603.29203#page=6) appears above $+5\ \mu{\rm m}$ at **both** times. The bound allows arbitrary subsequent excitation by the sweep. Section III C writes a first moment without an explicit division by $N$. The apparent mismatch applies only if the curve is the continuously sampled, normalized center of mass of the entire cloud in the displayed units. The normalization, time grid and raw observable need to be checked before interpreting it. The estimate below controls even the force on density far ahead of the cloud.
2. For a complete weak sweep, the energy in **any fixed group** of odd internal density modes up to 3 Hz, at any stationary point of that energy versus speed above $1.36\ \mu{\rm m}/{\rm ms}$, is below $2.3\times10^{-9}$ of the simultaneous dipole energy if the eighth-moment radius is at most $8\ \mu{\rm m}$. For even modes the bound is $1.7\times10^{-8}$. The radius condition is illustrative and testable. This collective bound accounts for the different wave numbers seen by different modes.

The second result limits direct linear energy resonances. A small energy in a soft mode can still change the density between droplets substantially. The strong collision regime and the locations of the observed maxima of the density estimator remain open.

## 1. A half-period test without discarding the Gaussian tail

Use micrometres and milliseconds, with $h=\hbar/m\simeq0.3873$ in these units for dysprosium-164. Write $\omega=\omega_x=2\pi(0.019)$, $z=-27+vt$, $w=0.31$, $B=V_0/m$ and $G(s)=\exp[-s^2/(2w^2)]$. Let $n=|\Psi|^2$ integrate to $N$, and let brackets denote spatial averaging against $n/N$. Let $E$ be the full time-dependent eGPE energy per unit total mass, including the beam. Assume a sufficiently regular finite-energy solution on all space without loss. Then

$$
 \ddot X+\omega^2X=F,\qquad F=-B\langle G'(x-z)\rangle,\qquad
 \frac{dE}{dz}=F,\qquad |F|\le A=\frac B{w\sqrt e}.
 \tag{1}
$$

The first equation follows by integrating the momentum balance. The kinetic, contact and LHY stresses give zero net force and the dipolar pair force cancels by antisymmetry. The work equation follows from the explicit time derivative of the potential. The chemical potential is not used as the energy. In the absence of the beam this is the familiar dipole constraint. [Guo et al., Fig. 2](https://arxiv.org/pdf/1906.04633) already explain how the low-frequency out-of-phase mode preserves the center of mass. Here we need a bound while the beam is still moving.

For the standard principal-value dipole convention in Eqs. (1)–(2) of the sweep paper, the Fourier multiplier divided by mass is $4\pi h^2 a_{\rm dd}(3k_z^2/k^2-1)$, where $k_z$ is along the polarization. This follows by taking two derivatives of the Coulomb kernel with the isotropic contact term removed. Set

$$
 u=4\pi h^2(a_{\rm dd}-a),\qquad
 g=\frac{128\sqrt\pi}{3}h^2a^{5/2}
 \left(1+\frac32(a_{\rm dd}/a)^2\right),\qquad
 C=\frac u6\left(\frac{5u}{6g}\right)^2 .
$$

Parseval bounds the contact plus dipolar energy from below by $-u\int n^2/(2N)$. Adding the LHY energy gives the lower bound $\langle-un/2+2gn^{3/2}/5\rangle\ge-C$ by scalar minimization. Thus

$$
 Y=E+C\ge\omega^2\langle x^2\rangle/2.
$$

A no-beam ground state has energy at most the value at the spherical Gaussian $n=n_p\exp(-|\mathbf r|^2/s^2)$, $n_p=N/(\pi s^2)^{3/2}$, $s=4$. Its dipolar energy vanishes by angular averaging. With the beam added we have

$$
 Y(-27)\le C+B+
 \frac{3h^2}{4s^2}+\frac{s^2}{4}\sum_i\omega_i^2+
 \frac{2\pi h^2a n_p}{2^{3/2}}+\frac{2g n_p^{3/2}}{5(5/2)^{3/2}}
 =:Y_0.
$$

This also holds for a ground state prepared with the beam. For a metastable preparation use a measured initial energy bound instead. For $N=80000$, $a=86a_0$, $a_{\rm dd}=131a_0$, trap frequencies $(19,53,81)$ Hz and height 10 in axial trap units, $C\simeq2.076$, $Y_0\simeq4.4464$, $A\simeq0.90463$.

For $z\ge Z=158$ put $d(z)=4+0.01(z-Z)$, $p(z)=z-d(z)$, $Q=2A/\omega^2$. On $x< p(z)$ the force magnitude is at most $H(z)=Bd(z)G(d(z))/w^2$. On the complementary region the probability is at most $\langle x^2\rangle/p(z)^2$. Consequently

$$
 |F|\le QY/p(z)^2+H(z),\qquad
 Y(z)\le\left[Y_0+A(Z+27)+100BG(4)\right]
 \exp\left(\frac{Q}{0.99(Z-4)}\right)=:Y_*.
$$

The second bound integrates (1) up to $Z$, then uses the integrating factor for $Y'\le QY/p^2+H$. Both coefficients have finite integrals on the remaining half-line. Numerically $Y_*<400$. Variation of constants over half a trap period now gives

$$
 |X(t)+X(t+\pi/\omega)|
 \le \frac{2}{\omega^2}\left[\frac{QY_*}{p(z(t))^2}+H(z(t))\right].
 \tag{2}
$$

Indeed the forcing kernel is $\sin(\omega s)/\omega$ on $0\le s\le\pi/\omega$, and both majorants decrease. At $t=2250$ ms and the quoted speed, $z=6745.5$, giving $0.158$ micrometres after rounding. This leaves considerable margin even for uncertainty in initial energy. The code uses $H(Z)$ as an upper bound in (2).

The visual comparison uses only a coarse inequality on the plotted line. At 170 dpi the horizontal plot limits are approximately pixels 224 and 653 for 0 and 3000 ms. The two times correspond to columns 546 and 550, both near the gold crest. No raw samples were available here. A sparsely sampled or rescaled signal could be misleading. Check the clock, the actual obstacle trajectory, the full-domain moment, sampling and boundary flux before assigning a mode. For example, the stated $19.5\ \mu{\rm m}$ travel to first encounter takes 10.54 and 5.57 ms at speeds 1.85 and 3.5, whereas Sec. III B quotes stage-II intervals starting around 340 and 186 ms. These clocks need reconciliation if stage II starts at first encounter. This does not diagnose the cause or exclude slow oscillations of the droplet peaks relative to the background. Appendix A with loss is outside the test.

## 2. A bound at a speed resonance, summing over an entire band

Consider linearization about a stationary, reflection-even, current-free stable state. Use the initial state's spectrum for a weak sweep from rest. A supersolid at another scattering length is a different reference state. Take real displacement eigenvectors $\mathbf e_j$ with positive frequencies $\Omega_j$ and $\langle\mathbf e_i\cdot\mathbf e_j\rangle=\delta_{ij}$, now using the equilibrium density. The hypothesis is the usual conservative small-oscillation description. In the eGPE action the linearized continuity equation gives $\delta n=-\nabla\cdot(n\boldsymbol\xi)$ for a displacement $\boldsymbol\xi$ whose time derivative is the irrotational velocity. The kinetic form per unit mass is $\langle|\dot{\boldsymbol\xi}|^2\rangle/2$ and the restoring form is the symmetric density energy Hessian evaluated on $\delta n$, including quantum pressure. Diagonalize on the physical displacement subspace, omitting zero modes. Only orthonormality of the chosen modes and the dipole mode $\mathbf e_c=\hat x$ is needed.

Write $e_j=(\mathbf e_j)_x$. It has opposite reflection parity to the density fluctuation, and $\langle e_j\rangle=0$ for internal modes. Projecting the force gives

$$
 \ddot q_j+\Omega_j^2 q_j=-B\langle e_j G'(x-z)\rangle .
$$

For a complete passage $z=-\infty$ to $+\infty$ the final oscillator energy per unit mass is half the squared modulus of the force transform at $\Omega_j$. Fourier transforming the moving Gaussian gives, to quadratic order in beam height,

$$
 E_j=\frac{\pi B^2w^2}{v^2}|a_j|^2,\qquad
 a_j=k_j e^{-w^2k_j^2/2}S_j,\qquad k_j=\Omega_j/v.
 \tag{3}
$$

Here phases irrelevant to the energy were dropped. For odd internal **density** modes $S_j=\langle e_j(\cos(k_j x)-1)\rangle$. For even density modes $S_j=\langle e_j\sin(k_j x)\rangle$. For the dipole use $S_c=\langle\cos(k_c x)\rangle$, $k_c=\omega/v$. In particular the heights of all mode energies scale together as $V_0^2$ and have no isolated positive-height maxima at this order.

Let $R\ge\langle x^8\rangle^{1/8}$, $K=\Omega_{\max}/v$, $P_r=\Pr(|x|>r)$. Take a fixed finite group of internal modes of the same density parity with $0<\Omega_j\le\Omega_{\max}$. Define $I_p=\int_0^\infty r^p\sqrt{P_r}\,dr$. Using $\sqrt{P_r}\le\min(1,R^4/r^4)$ gives

$$
 I_0\le 4R/3,\qquad I_1\le R^2,\qquad I_2\le4R^3/3 .
$$

The different wave numbers in (3) preclude simply using a single fixed-wavevector sum rule. For any common scalar function $h_r(x)$ with $|h_r|\le{\bf1}_{|x|>r}$, Bessel's inequality for $h_r\hat x$ gives $\sum_j|\langle e_j h_r\rangle|^2\le P_r$. Write the odd kernel $\cos(k_j x)-1$ as the integral of $-k_j\sin(k_j r){\bf1}_{|x|>r}$ over $r\ge0$. For the even kernel use $k_j\cos(k_j r)\operatorname{sgn}(x){\bf1}_{|x|>r}$. The triangle inequality in the vector of amplitudes then gives

$$
 \|a_{\rm odd}\|_2\le K^3 I_1,\qquad
 \|a_{\rm even}\|_2\le K^2 I_0,\qquad
 a_c\ge M=k_c e^{-w^2k_c^2/2}(1-k_c^2 R^2/2).
 \tag{4}
$$

The last bound uses $\cos u\ge1-u^2/2$. Where $M>0$, squaring the ratios to $M$ bounds the band energy relative to the dipole.

### Why a stationary point costs more

Differentiate with respect to $\log(1/v)$, so every $k_j$ is dilated together. Put $m=2$ for odd and $m=1$ for even density. For the respective scalar kernels $f(u)=\cos u-1$ and $\sin u$ define $D_m(u)=uf'(u)-mf(u)$, and set

$$
 b_j=k_j e^{-w^2 k_j^2/2}\langle e_j D_m(k_jx)\rangle .
$$

The derivative of $a_j/v$ is $[(2+m-w^2k_j^2)a_j+b_j]/v$. At any differentiable extremum of the **sum of energies** in (3), the inner product of this derivative with $a/v$ vanishes. Thus

$$
 (2+m-w^2 K^2)\|a\|_2\le\|b\|_2.
$$

For odd density, $D_2'= \sin u-u\cos u$ has magnitude at most $u^2/2$ by integrating $u\sin u$. For even density, $D_1'=-u\sin u$ has magnitude at most $u^2$. Both $D_m(0)=0$. Use the same threshold integrals with $k_jD_m'(k_jr)$ in place of the previous integrands. This gives the stronger bounds at stationarity when the denominators are positive,

$$
 \|a_{\rm odd}\|_2\le\frac{K^4 I_2}{2(4-w^2K^2)},\qquad
 \|a_{\rm even}\|_2\le\frac{K^4 I_2}{3-w^2K^2}.
 \tag{5}
$$

For a mixed group, the same inner product gives a bound on its norm with numerator $\sqrt{5}K^4 I_2/2$ and denominator $3-w^2 K^2$. No sign or node-count assumption on the eigenvectors enters these bounds.

For $\Omega_{\max}/(2\pi)=3$ Hz, $R=8\ \mu{\rm m}$ and the paper's $w,\omega$, the following are upper limits on band energy divided by dipole energy, rounded up. The last two columns apply at stationarity of the indicated band's energy, not stationarity of a ratio.

| Speed in micrometres/ms | Odd | Even | Odd stationary | Even stationary |
|---:|---:|---:|---:|---:|
| 1.36 | $6.65\,10^{-6}$ | $9.61\,10^{-4}$ | $2.27\,10^{-9}$ | $1.62\,10^{-8}$ |
| 1.85 | $1.47\,10^{-6}$ | $3.93\,10^{-4}$ | $2.71\,10^{-10}$ | $1.93\,10^{-9}$ |
| 3.01 | $1.75\,10^{-7}$ | $1.24\,10^{-4}$ | $1.22\,10^{-11}$ | $8.64\,10^{-11}$ |

All four bounds decrease with increasing speed in this range, directly by canceling one power of $1/v$ between numerator and $M$. The formula applies to two, four or six droplets with their own $R$. For fixed speed and cutoff the stationary energy bounds scale as $R^6/(1-k_c^2R^2/2)^2$ where the denominator's unsquared factor is positive. This dependence matters when comparing atom numbers.

### Assumptions on the initial tails and launch

A mixture of Gaussian axial peaks centered within $\pm7.5\ \mu{\rm m}$ with full width at half maximum $0.9\ \mu{\rm m}$ has eighth-moment radius at most $7.568\ \mu{\rm m}$. This explains the example using the ground-state scales of Secs. II and III A. It does not determine the eighth moment of a simulated density, especially a broad supersolid. Measure that moment first.

For a launch at $-27$ instead of minus infinity, the omitted amplitude vector has norm bounded by

$$
 \eta=\frac{1}{\sqrt{2\pi}w}\int_{27}^\infty
 \langle G'(x+s)^2\rangle^{1/2}\,ds .
$$

This follows directly from projecting the omitted force and applying Bessel before time integration. It controls the amplitude in (4) before dropping phases, so add $\eta$ to the internal norm bound and subtract it from $M$. For the Gaussian example split at $|x|=s/2$. The inner part contributes at most $2G(27/2)$ before division by $\sqrt{2\pi}w$. For the outer part bound the derivative by $1/(w\sqrt e)$ and the square root of the tail probability by $\sqrt2\exp[-(s/2-7.5)^2/(4\sigma^2)]$, $\sigma=0.9/\sqrt{8\log 2}$. Using $\int_6^\infty e^{-y^2/(4\sigma^2)}dy\le(2\sigma^2/6)e^{-36/(4\sigma^2)}$ gives $\eta<7\times10^{-28}$ in inverse micrometres. A small amplitude error alone does not control a derivative. Equation (5) as stated applies to complete sweeps.

For a finite launch one can also correct (5). Define $\eta_1$ by inserting $s$ in the integral defining $\eta$. Choose the time origin at barrier crossing of zero, before differentiating, so the omitted amplitude $\delta a$ has an oscillating factor $e^{-ik_js}$ up to a constant phase. Its log derivative has norm at most $K\eta_1$. In the stationarity argument replace $a$ by $a+\delta a$ and $b$ by $b+\partial_{\log(1/v)}\delta a-(1+m-w^2 k_j^2)\delta a$ componentwise, using the real part of the complex inner product. For $wK<1$ add $(1+m)\eta+K\eta_1$ to each numerator of (5) and use $M-\eta$ for the dipole. For the Gaussian illustration the same split gives

$$
 \sqrt{2\pi}w\,\eta_1\le
 2(27+4w^2/27)G(27/2)
 +\frac{\sqrt2}{w\sqrt e}\,8\sigma^2(1+7.5/6)e^{-36/(4\sigma^2)}.
$$

Here the first term uses integration by parts and the second uses the same Gaussian tail inequality. The resulting $\eta_1<2\times10^{-26}$ has negligible effect at the three tabulated speeds.

## 3. Which lines should be visible in the density estimator?

Equation (4) of the paper uses a fixed symmetric window of half-length $L=20\ \mu{\rm m}$. For a smooth positive axial profile $\rho$ let $J=\int_{-L}^L dx/\rho$, proportional to the reciprocal of the reported estimator with fixed normalization. For a rigid translation $X$ of an even profile $\rho_0$, write $h_0=1/\rho_0$. Then

$$
 J(X)=\int_{-L-X}^{L-X} h_0(y)\,dy
 =J(0)+h_0'(L)X^2+O(X^4).
$$

Thus harmonic translation alone can generate a 38 Hz component, and to all orders only even harmonics of 19 Hz. In a window recentered on the total first moment, all pure translation terms vanish. For a small odd density variation $q\,u(y)$ in that frame, $h_1=-u/\rho_0^2$ is odd. The integral of its linear term vanishes at $X=0$ but contributes $-2h_1(L)Xq$ in the lab window to second order. A 3 Hz odd internal oscillation together with a 19 Hz dipole therefore permits **16 and 22 Hz** in the lab estimator, with equal leading sideband magnitudes for pure sinusoids, and **6 Hz** from $q^2$. The mixed terms disappear upon recentering. These selection rules also hold for the reciprocal by Taylor expansion. Even density modes can enter at their own frequencies at first order. The coefficients can vanish or other modes can overlap these lines. The Taylor expansion needs small relative perturbations even in the low-density gaps and near the ends of the window.

A useful reanalysis would compare total and peak centroids, verify (2), then compare both estimator windows with a projection onto internal modes. The energy test concerns direct forcing near a single stable equilibrium. It cannot rule out nonlinear population of soft modes by collisions, beating, or large estimator changes from weak filling of a gap. The source also reports a response in density contrast, so a window artifact alone is not established. No microscopic identification of the strong-drive peaks in Figs. 6 and 8 or proof of phase coherence follows here.

## Reproduction and scope of checks

Run `python -B -I -X utf8 check.py` with Python 3.14.0 and the standard library. The script evaluates the bounds, compares the Gaussian force transform against direct quadrature on a synthetic four-site array, and checks the log derivatives by finite differences. All numerical evaluations use floating point. The test uses no private simulation output and does not reproduce a three-dimensional eGPE evolution. For context on energy-weighted spectral analysis see [the supersolid scissors-mode calculation](https://arxiv.org/pdf/2112.12749) and [the dynamic structure factor review](https://arxiv.org/pdf/cond-mat/0407361). The bounds here are derived directly above.
