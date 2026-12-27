# PC-2748 · Can one time of flight identify the phase relaxation time of a four-droplet chain?

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002748/) · [Research log](log.md) · [Python tests](check.py) · [Output](check_output.txt)

**Partial result.** For the representative spacing and expansion time in the Dy experiment, I construct two release ensembles with identical in-situ and ballistic time-of-flight (TOF) profiles at every hold time. Both show increasing coherence with the same initial and final values. Their in-trap phase relaxation times differ by a factor of four, generalizable to an arbitrarily large factor. A focused measurement would distinguish them. I derive a spacing-tolerant phase estimator for that measurement and give separate conditional predictions for compression and phase locking. The actual fast-ramp damping rates remain unknown.

## Which clock is measured?

[Sohmen et al., Figs. 1–4](https://arxiv.org/pdf/2101.06975) report chains of three to six peaks at about $3\,\mu{\rm m}$ spacing, a four-peak example and a 35 ms TOF example. In the 225 ms ramp protocol the count settles around hold time 150 ms. The fitted spatial correlation length tracks the cloud extent as the condensed population changes. It does not specify a distribution of individual gaps. The roughly 40 ms offset in the rises of the two phasor observables in Fig. 3 concerns a **500 ms slow ramp** stopped at different crop times. The text describes a similar effect for the fast ramp. An onset offset cannot determine a decay constant after the count has settled.

[Bland et al.](https://arxiv.org/abs/2107.06680) study two-dimensional formation. [Kirkby et al.](https://arxiv.org/pdf/2411.18395) treat interaction quenches. The phase recovery measured by [Ilzhöfer et al.](https://arxiv.org/pdf/1912.10892) starts from a deliberately dephased state. None of these rates is substituted for the evaporative hold rate here.

## 1. An ambiguity in the decay exponent, even with full images

Use a normalized axial release field $\psi(x)$ with a common separable transverse factor and ideal free flight for $T$. A final position $X$ has density proportional to
$$
\left|\int e^{-imXx/(\hbar T)} e^{imx^2/(2\hbar T)}\psi(x)\,dx\right|^2 .
$$
Finite-flight phases are well known from [Gerbier et al.](https://arxiv.org/pdf/0808.2212). Conjugation plus spatial reversal of the function inside a Fourier transform preserves its modulus [Jaganathan, Eldar and Hassibi, Sec. 1.1](https://arxiv.org/pdf/1510.07713). The following construction uses this ambiguity to change a **relaxation law** while preserving both endpoints and the entire measured time series.

Let the four centers be $x_j/d=(-3/2,-1/2,1/2,3/2)$ and $f$ a real even nonnegative normalized packet supported on $[-w,w]$, $2w<d$, with its peak at zero. Define
$$
\alpha=\frac{md^2}{\hbar T},\quad z=e^{-h/u},\quad
\theta=\alpha(1+z),\quad
\psi_\sigma(x)=\frac{e^{-imx^2/(2\hbar T)}}{2}
\sum_{j=1}^4 c_{\sigma j} f(x-x_j),
\qquad c_\sigma=(1,e^{-i\sigma\theta},e^{-i\sigma\theta},1).
$$
Here $h\ge0$ is elapsed time from a chosen late reference hold, $u>0$ is arbitrary and $\sigma=\pm1$. For $m=164$ atomic mass units, $T=35$ ms and $d=3\,\mu{\rm m}$ one gets $\alpha=0.664035$ rad, below $\pi/4$. The quadratic phase gives a velocity of magnitude $129\,\mu{\rm m/s}$ at the outer peaks. Its kinetic energy alone is $1/(\omega T)^2=0.01596$ times the axial trap potential energy for $\omega=2\pi\times36\,{\rm s}^{-1}$. No assumption of a large energy excitation is needed for this chirp.

Both signs give identical trapped densities. After the ballistic quadratic phase cancels the chirp, the two integrands before Fourier transformation are even and complex conjugate. Every TOF pixel agrees. In particular let $F_s$ denote the integral of the TOF density times $e^{ikX}$, with $k=ms/(\hbar T)$. At $s=d$, $k=0.221345\,\mu{\rm m}^{-1}$. Only adjacent packets overlap in the autocorrelation at that lag. Compare this observable to the mean of the three unit phase differences between **in-trap peak centers**,
$$
\frac{4F_d}{3}=\frac{1+2\cos\theta}{3},\qquad
C_\sigma=\frac{1+2\cos(\alpha-\sigma\theta)}{3}.
$$
Indeed the outer-to-inner center bond on the left has phase $\alpha-\sigma\theta$ and its mirror has the opposite phase. The in-trap integrated autocorrelation at lag $d$ equals $3 C_\sigma H/4$ with $H=\int f(y)^2\cos(ky)\,dy$ independent of time and sign. Thus the ambiguity also affects a spatially averaged one-body observable. The chosen $4/3$ normalization facilitates this comparison. No identification with a particular experimental rescaling of a phasor is necessary because the full images coincide.

Take ensemble I always on the positive branch and ensemble II on the negative branch with probability $p=c z^b(1-z)$ and otherwise positive. For $0<b<1$ and $0<2c<\alpha b/(1+b)$ the following are two increasing coherences,
$$
 C_{\rm I}=\frac{1+2\cos(\alpha z)}{3},\qquad
 C_{\rm II}= C_{\rm I}-\frac{4}{3}p\sin\alpha\sin\theta .
$$
To see monotonicity, differentiate with respect to $z$. On $z\le b/(1+b)$ both $p$ and $\sin\theta$ are increasing. On the remaining interval $-p'\le c$ since
$z^{b-1}[(b+1)z-b]$ increases there to one. The positive term in $C'_{\rm II}$ is at most $4c\sin\alpha/3$, dominated by $2\alpha\sin(\alpha z)/3\ge 2\alpha z\sin\alpha/3$. Both measured and true coherences are positive throughout.

The endpoint ensembles themselves coincide. However,
$$
1-C_{\rm I}\sim\frac{\alpha^2}{3}z^2,\qquad
1-C_{\rm II}\sim\frac{4c}{3}\sin^2\alpha\, z^b .
$$
The measured $4F_d/3$ rises from 0.493566 to 0.858341 with tail time $u$. The two actual phase tail times are $u/2$ and $u/b$. For $b=1/2,\ c=0.1$ the difference is already visible at $h=2u$, where $C_{\rm I}=0.997310$ and $C_{\rm II}=0.979418$. Taking smaller $b$ with admissible $c$ increases the asymptotic ratio, at the cost of a smaller tail amplitude.

**Robustness and scope.** The image ambiguity persists with a weak coherent bridge. Write the unchirped fields as $g(x)e^{-i\sigma\theta M(x)}$ with $g$ even, nonnegative and normalized and $M$ even, between zero and one, equal to one on the inner packets and zero on the outer packets. Interpolate $M$ smoothly in the gaps. Replacing the original amplitude $g_0$ by a fixed such $g$ with the same peaks leaves the peak-phase calculation intact. For $\delta=\|g-g_0\|_2$, the change in $F_d$ is at most $2\delta$ by unitarity of translation and the change in its $\theta$ derivative is at most $4\delta$ by the product rule and $\|M\|_\infty\le1$. Evenness makes $F_d$ real. Hence for $\delta<\sin\alpha/8$ the phasor remains positive and rising with the same tail exponent.

This is an inverse problem for independent destructive snapshots without a dynamical prior. The ensembles are admissible release fields, **not demonstrated trajectories of the same autonomous evaporative dynamics**. In particular, a fixed inward velocity field with a stationary density would require additional currents or sources during a hold. Independent velocity data, calibrated nonlinear expansion or a validated dynamical model could exclude these histories. This construction does not establish a bias in any specific recorded shot.

## 2. A focused comparison that tolerates varying spacings

For a linear axial evolution with final coordinate $X=A x+B p_x/m$, let $k=ms/(\hbar B)$ with $B>0$. Symmetric factorization of the translation and multiplication operators in $e^{ikX}$ gives
$$
 F_s(A,B)=\int e^{ikAx}\Gamma_s(x)\,dx,\qquad
 \Gamma_s(x)=\mathbb E[\psi^*(x-s/2)\psi(x+s/2)].
$$
The expectation is taken over shots normalized individually. Free flight has $A=1,B=T$. Inspired by [Bose-gas focusing](https://arxiv.org/pdf/0911.5250), consider an ideal axial harmonic pulse of duration $\tau$ followed by the same free time $T$. Matrix multiplication gives
$$
 A=\cos(\omega\tau)-\omega T\sin(\omega\tau),\qquad
 B=\sin(\omega\tau)/\omega+T\cos(\omega\tau).
$$
Choose $\tau=\arctan[1/(\omega T)]/\omega=0.555486$ ms, so $A=0$ and $B=35.278109$ ms. Then $F_s^0=\int\Gamma_s$ directly separates the two ensembles at $s=d$. For a pulse timing error $\Delta$, **retuning $k$ to the actual $B$**, the residual $kA=-(ms\omega/\hbar)\tan(\omega\Delta)$ yields
$$
 |F_s-F_s^0|\le |kA|\int |x|\,|\Gamma_s(x)|\,dx .
$$
At $s=d$, $w=0.5\,\mu{\rm m}$, the overlap midpoints have $|x|\le3.5\,\mu{\rm m}$ and $\int|\Gamma_s|\le1$. A $10\,\mu{\rm s}$ timing error thus contributes at most 0.01388 in absolute unscaled phasor. Interaction effects during the pulse and flight are excluded. The bound alone gives no guarantee for a dipolar gas.

A single lag can lose contrast just because the gaps wander. In a **separate, flat intradroplet phase model** write
$\psi(x)=\sum_j e^{i\phi_j}g_j(x-x_j)$
with $g_j$ real, nonnegative and confined to half-width $w$. Allow arbitrary correlations of shapes, phases and spacings. Suppose every gap lies in $[d_-,d_+]$ and $4w<2d_--d_+$. Then the window $W=[d_--2w,d_++2w]$ lies strictly between the same-packet and second-neighbor lag ranges. For matched trapped and focused ensembles with $n=|\psi|^2$ per shot,
$$
 \frac{\int_W F_s^0\,ds}
 {\int_W ds\int dx\,\mathbb E\sqrt{n(x-s/2)n(x+s/2)}}
 =
 \frac{\mathbb E\sum_j l_j l_{j+1} e^{i(\phi_{j+1}-\phi_j)}}
 {\mathbb E\sum_j l_j l_{j+1}},\qquad l_j=\int g_j(y)\,dy .
$$
Indeed $(x,s)\mapsto(x-s/2,x+s/2)$ has unit Jacobian and the window includes each adjacent product in full. Compute the square root before shot averaging. The weights survive, so a changing population distribution can change the result even with unchanged phases. In a synthetic test with unequal packets and gaps in $[2.75,3.25]\,\mu{\rm m}$, $w=0.45\,\mu{\rm m}$, direct summation over $W=[1.85,4.15]\,\mu{\rm m}$ recovers the weighted mean $0.793933+0.006454i$. Phase gradients, valleys, thermal backgrounds and finite imaging resolution need separate calibration.

## 3. Two conditional dynamical predictions after count stabilization

These separate hypotheses concern hold dynamics, independently of the counterexample in Section 1.

### Compression of the array

Following the distinction between classical droplet motion and superfluid counterflow in [Mukherjee and Reimann](https://arxiv.org/pdf/2212.09658), consider rigid droplets with constant populations $N_j$, masses $mN_j$, viscous acceleration $-2\gamma\dot x_j$ and potential
$$
 U=\tfrac12m\omega^2\sum_j N_jx_j^2
 +D\sum_{j<k}N_jN_k|x_j-x_k|^{-3},\qquad D=\mu_0\mu^2/(4\pi).
$$
This is the point limit transverse to the dipoles. An ordered equilibrium vector $x^*$ is unique for given positive populations by strict convexity, confinement and divergence at collisions. For initial displacement and velocity proportional to $x^*$, the exact motion is $x_j=a(h)x_j^*$ with
$$
 \ddot a+2\gamma\dot a+\omega^2(a-a^{-4})=0 .
$$
Every repulsive acceleration at the scaled positions is $a^{-4}$ times its equilibrium value. Each equilibrium gap $d_j^*$ therefore acquires the **same fractional fluctuation**.

For illustration put the nominal fast-ramp $10^4$ condensed atoms entirely in four equal droplets, take $\mu=10$ Bohr magnetons as a rounded input and ignore all finite-size and contact corrections. For positions $(-r,-1,1,r)L$ define
$$
 G(r)=1/16+(r+1)^{-4}-(r-1)^{-4},\qquad
 K(r)=(2r)^{-4}+(r+1)^{-4}+(r-1)^{-4}.
$$
Force balance gives $rG=K$, $L^5=3DN_jG/(m\omega^2)$. The result is $r=3.12577$, giving gaps $(3.211,3.021,3.211)\,\mu{\rm m}$. The mean $3.147\,\mu{\rm m}$ is near the reported rough scale. Reaching exactly $3\,\mu{\rm m}$ would multiply the effective repulsion or population by 0.787. The rough spacing cannot validate a point model.

For $a=1+\epsilon$, linearization gives an undamped frequency $\sqrt{5}\omega/(2\pi)=80.50$ Hz, period $12.42$ ms, independent of all $N_j$. For $0<\gamma<\sqrt{5}\omega$ put $\Omega^2=5\omega^2-\gamma^2$. Then
$$
 \epsilon(h)=e^{-\gamma h}\left[
 \epsilon(0)\cos(\Omega h)+
 \frac{\dot\epsilon(0)+\gamma\epsilon(0)}{\Omega}\sin(\Omega h)\right].
$$
At fixed populations the predicted pooled gap law is the equally weighted mixture over $j$ of the laws of $d_j^*(1+\epsilon(h))$ for the sampled initial conditions. The covariance matrix is proportional to $d^*(d^*)^{\mathsf T}$ with coefficient $\operatorname{Var}(\epsilon(h))$. Under bounded initial second moments this has an $e^{-2\gamma h}$ envelope with a constant and a possible $2\Omega$ harmonic. Independent stationary additive noise convolves the mixture and adds constant covariance. For $\gamma>\sqrt{5}\omega$ the slow generic amplitude rate is $\gamma-\sqrt{\gamma^2-5\omega^2}$. At critical damping a linear polynomial multiplies the exponential.

Try hold-time increments around 2 ms to resolve even the undamped variance harmonic. Test for a common fractional mode before extracting damping. Counterflow, nonuniform damping, higher modes and changes of $N_j$ can invalidate the prediction. Even an adiabatic common population drift rescales the gaps by the fifth root of the population ratio here.

### Relaxational phase locking

As a second hypothesis take a nearest-neighbor energy $-J\sum_j\cos(\phi_{j+1}-\phi_j)$ with $J>0$ and overdamped phase descent with mobility $\mathcal M$. Linearization gives $\dot\phi=-\kappa L_{\rm path}\phi$ where $\kappa=\mathcal M J$ and $L_{\rm path}$ is the open-chain Laplacian. For $K_0$ sites its first nonconstant mode has components $\cos[\pi(j-1/2)/K_0]$, verified by substitution, and amplitude rate
$$
 r_\phi=4\kappa\sin^2[\pi/(2K_0)] .
$$
For four droplets $r_\phi=0.585786\kappa$. A uniform phase shift is irrelevant. Inertia can produce oscillatory recovery outside this model.

In a single-mode interval assume each initial bond angle $\vartheta$ evolves as $\vartheta e^{-r_\phi h}$. The following bound imposes this law exactly. Restrict to time-independent shot and bond weights and $|\vartheta|\le\beta<\pi$. Let $C$ be the real part of the weighted phase observable in Section 2 with $C(0)<1$. For $v=e^{-r_\phi h}$,
$$
 v^2\ \le\ \frac{1-C(h)}{1-C(0)}\
 \le\ \frac{\sin^2(v\beta/2)}{\sin^2(\beta/2)} .
$$
The ratio is a convex average of $\sin^2(vx)/\sin^2x$ with $x=|\vartheta|/2$ and weights proportional to the initial deficits. This function increases from $v^2$ since $x\cot x$ decreases. Thus the first $1/e$ deficit time satisfies
$$
 \tfrac12 \le r_\phi h_{1/e}\le
 -\log\left[\frac{2}{\beta}\arcsin(e^{-1/2}\sin(\beta/2))\right].
$$
For $\beta=\pi/2$ the upper endpoint is 0.572046 and a four-site mode saturating the cap with equal bond weights gives 0.552143. This tests the assumed linear law. The nonlinear Josephson flow need not be linear at such angles. The small-angle tail time is $1/(2r_\phi)$.

### What would settle the rates?

Use matched hold times, count and condensed-number bins, verifying selection equivalence if bins are inferred indirectly from different images. Check spacing covariance and loss drift, compare focused and ordinary TOF, and test isolated neighbor lags and fixed phase weights before fitting. Count stabilization fixes neither $\gamma$ nor $\mathcal M J$. No matched fast-ramp raw series, microscopic damping calculation or calibration of interaction effects in release is supplied. Quantitative equilibration times for the actual dysprosium protocol near $85\,a_0$ remain open.
