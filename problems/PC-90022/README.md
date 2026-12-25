# PC-90022 | A vanishing frequency scale for inclusion-induced erasure

**Partial result.** Assume the positive unseeded memory in [issue 506](https://github.com/OpenRSI-Foundation/physics-commons/issues/506). For every fixed inclusion the phase-averaged running spin memory at time $T=A r$ tends to the same positive constant $Q\ge q_0$, for **every** fixed $A>0$. This includes arbitrarily large multiples of the distance, well past a usual Lieb–Robinson cone. In fact the conclusion extends to $r\le T\le r h(r)$ for a single $h(r)\to\infty$ determined by the strong-field full line.

The spectral version is sharper. A packet of mass $Q$ lies in a window of width $o(1/r)$ for **all** the seeds. Exact erasure would require the entire packet to sit at nonzero frequencies along a subsequence of the remote windows. We quantify this, give two sufficient conditions for $q_b=Q$ and obtain a lower bound on the cost of local commutator tests. I cannot exclude such a packet moving toward zero without ever placing weight exactly there. Thus the original implication remains open at unmatched fields.

## Measures and scales

Measure time in units of $1/J$, frequencies in units of $J$, and keep $w=W/J$ fixed. The chain is the isotropic nearest-neighbor spin-$1/2$ chain on $j\ge1-b$ with exchange one, fields $w\cos(2\pi\alpha j+\phi)$ for $j\ge1$ and $\frac12\cos(2\pi\alpha j+\phi)$ for $j\le0$, with the specified golden frequency. Use the infinite-volume tracial Hilbert space, inner product $\tau(X^\dagger Y)$, local $Z_r=\sigma_r^z$, and generator $\mathcal L_b$ in $\tau_t=\exp(it\mathcal L_b)$, so $\mathcal L_b X=[H_b,X]$ locally. Let $\mu_{b,r}$ be the phase-averaged spectral probability measure of $Z_r$ for this self-adjoint generator. Its Fourier transform is the phase-averaged autocorrelation and
$$
 m_{b,r}=\mu_{b,r}(\{0\}),\qquad q_b=\liminf_{R\to\infty}
  R^{-1}\sum_{r=R+1}^{2R}m_{b,r}.
$$
The atom is the average of the fixed-phase infinite-time memories by bounded convergence. All measures below use the thermodynamic limit first.

On the **full** line use amplitude $w$ everywhere and the same uniform phase. Write $\mu$ for the corresponding spectral measure of a marked spin. This is site-independent by rotation of the phase. Define
$$
 Q=\mu(\{0\}),\qquad
 B(r)=e^{-a r}+\int_{\omega\ne0}(1+r|\omega|)^{-4}\,d\mu(\omega)
                                                        \tag{1}
$$
where $a>0$ is sufficiently small as below. In particular $B(r)\downarrow0$ with no rate hypothesis.

For any $0<\delta\le1$ and every fixed $K\ge1$, the following bounds hold with constants independent of $r,\delta$,
$$
 \begin{aligned}
 \mu_{b,r}(|\omega|\le\delta/r)&\ge Q-C B(r)/\delta^2,\\
 \mu_{b,r}(\delta/r<|\omega|\le K/r)&\le C_K B(r)/\delta^2,\\
 \mu_{b,r}(|\omega|\le\delta/r)&\le Q+C\big(B(r)+\delta^2\big).
 \end{aligned}                                               \tag{2}
$$
In particular $m_{b,r}\le Q+C B(r)$ and $q_b\le Q$ even without the premise. Choosing $\delta=B(r)^{1/4}$ proves
$$
 q_b=Q-\limsup_{R\to\infty}\frac1R\sum_{r=R+1}^{2R}
     \mu_{b,r}\left(0<|\omega|\le B(r)^{1/4}/r\right).          \tag{3}
$$
The premise gives $Q\ge q_0>0$. Under erasure the limsup in (3) must equal $Q$, whereas it equals $Q-q_0$ in the unseeded chain. The order in (3) is essential. Subtracting a limit of the atom at *each fixed site* differs from first taking a spatial bulk limit of finite-time data.

## Proof by two filtered moments

The full and seeded Hamiltonians agree far to the right. Compare either evolution of $Z_r$ with dynamics on $j\ge1$ cut at the bond $(0,1)$. A Duhamel integral of the commutator of that bond with the cut dynamics and the [finite-range Lieb–Robinson estimate](https://arxiv.org/abs/0712.3318) give an error in operator norm at most $C e^{-a r}$ for $|t|\le c_* r$ with small fixed $c_*>0$. This works uniformly in phase since all interactions are bounded. One can first cut in a finite box and then take the thermodynamic limit. The external degrees of freedom with the bond removed do not affect the evolved spin. In particular
$$
 |\widehat\mu_{b,r}(t)-\widehat\mu(t)|\le C e^{-ar}
                       \qquad(|t|\le c_*r).                    \tag{4}
$$

Take an even nonnegative smooth bump $\eta$ of integral one supported in $[-1/2,1/2]$ and let $f(x)=|\widehat\eta(x)|^2$ using angular frequencies. Thus $0\le f\le1$, $f(0)=1$ and $1-f(x)=O(x^2)$. For fixed $0<c<c_*/2$ set
$Y=f(cr\mathcal L_b)Z_r$. Use a direct integral over the common phase when taking its norm. Both $f(cx)^2$ and $x^2 f(cx)^2$ have smooth Fourier transforms supported in $[-2c,2c]$, since multiplying by $x^2$ differentiates the convolution twice. Equation (4), integrated against those transforms, implies
$$
 \left|\|Y\|^2-Q\right|\le C_c B(r),\qquad
        \|r\mathcal L_bY\|^2\le C_c B(r).                       \tag{5}
$$
Indeed both multipliers decay at least as $(1+|x|)^{-4}$, and only the first takes value one at zero. The second moment in (5) is the extra information beyond a single time average. Its full-line zero atom contributes **nothing**.

Choose $c$ small enough that $f(cx)\ge1/2$ for $|x|\le K$. The mass of $f(cr\omega)^2 d\mu_{b,r}$ outside $\delta/r$ is at most $C_c B(r)/\delta^2$ by (5). This gives the first two bounds of (2), using $K=1$ for the first. Inside $\delta/r$ one can bound $f(cr\omega)^{-2}\le1+C\delta^2$ with that latter choice of $c$. This proves the last bound. Also $m_{b,r}\le\|Y\|^2$. Subtraction of the atom, averaging and taking the liminf prove (3) exactly.

## Running memory and a quantitative rate

The running time average is
$$
 \overline C_{b,r}(T)=\int\frac{\sin(T\omega)}{T\omega}\,d\mu_{b,r}(\omega)
$$
by symmetry of the tracial spectral measure. If $A>0$ is fixed and $A r\le T\le r B(r)^{-1/8}$, use $\delta=B(r)^{1/4}$. On $|\omega|\le\delta/r$ the kernel converges to one uniformly. The intermediate band up to $K/r$ has vanishing mass by (2) at each fixed $K$. Above it the absolute kernel is at most $1/(AK)$. Taking $r\to\infty$ then $K\to\infty$ proves convergence uniformly to $Q$ in this time range.

More generally it is enough that $\liminf T/r>0$ and $(T/r)\sqrt{B(r)}\to0$. Indeed one can then choose $\sqrt{B(r)}\ll\delta\ll\min(1,r/T)$. If the full-line off-zero weight below $x$ is $O(x^\kappa)$ with $0<\kappa<4$, dyadic summation in (1) gives $B(r)=O(r^{-\kappa})$. Every such running average up to $T=o(r^{1+\kappa/2})$ with $\liminf T/r>0$ retains $Q$. This conditional rate uses full-line data only. Higher finite $\kappa$ are covered by raising the exponent 4 in (1) above $\kappa$, since both multipliers in (5) are rapidly decreasing.

## Stability tests and the cost of a local certificate

Here are two separate ways the narrower scale matters.

* If for some $s>0$ the seeded measures obey
$$
 \limsup_{R\to\infty}\frac1R\sum_{r=R+1}^{2R}
  \int_{\omega\ne0}(r|\omega|)^{-s}\,d\mu_{b,r}(\omega)<\infty,
                                                               \tag{6}
$$
then $q_b=Q\ge q_0$ by (3). More generally it suffices that the averages of these integrals be $o(B(R)^{-s/4})$. This only concerns nonzero frequencies. The integral can be defined by continuous cutoffs vanishing at zero and increasing to the integrand away from zero, without first computing an infinite-time memory. For instance use $(r|\omega|)^{-s}\min(1,(n|\omega|)^{s+1})$ with value zero at zero.
* For a different test use arbitrary phase-dependent local observables $X$ in the direct integral, in the generator domain, and put $\mathcal D_b=i\mathcal L_b$. By $0\le f\le1$ and skew-adjointness,
$$
 \|Z_r-\mathcal D_bX\|\ \|Y\|
 \ \ge\ \|Y\|^2-\frac{C\sqrt{B(r)}}{r}\|X\| .                   \tag{7}
$$
Indeed $\langle Z_r,Y\rangle\ge\|Y\|^2$, and (5) bounds the cross term. The same bound holds for arbitrary domain vectors. At $Q>0$ any derivative approaching $Z_r$ to error $\le\sqrt Q/2$ must therefore have input norm at least $c_Q r/\sqrt{B(r)}$ eventually. If there are local inputs $X_r$ for which the window average of $\|Z_r-\mathcal D_b X_r\|^2-m_{b,r}$ tends to zero and the average of $\|X_r\|$ is $o(R/\sqrt{B(R)})$, then $q_b=Q$. Average (7), use (5), and apply Cauchy–Schwarz. The same conclusion applies if the residuals approach their local infima to this accuracy.

For the last assertion, the infimum of the squared residual over local inputs is $m_{b,r}$. Here is a domain justification. Local operators with bounded measurable phase coefficients form a dense invariant domain for the derivation itself. Their $n$th derivatives in operator norm are bounded by $C^n (p+n)!/p!$ times the original norm for initial support on the first $p$ sites including the seed, by the one-site support growth and summing the bounded interactions meeting the support. A vector orthogonal to their derivatives is thus orthogonal to every positive Taylor coefficient of each local orbit. Pairing with the orbit gives a real-analytic function of time, with the same local radius at every time by unitarity. It is constant, so the vector is invariant by density. This identifies the closed derivative range with the orthogonal complement of the invariant subspace.

Consequently if erasure occurs, then on remote windows approaching zero memory, **every** family of successful local approximations with mean squared error tending to zero requires inputs of norm at least $c_Q R/\sqrt{B(R)}$ on a fraction tending to one of the sites. There is also a support restriction. If $X$ acts only on the strong region, tracing out the seed in $\mathcal D_bX$ leaves exactly $\mathcal D_0 X$ since the exchange across the cut is traceless on the weak side. Thus the residual squared is at least $m_{0,r}$ by contractivity. Under the positive premise, a positive fraction of the successful tests must reach the seed, and also meet site $r$ or a neighbor since otherwise the derivative is orthogonal to $Z_r$.

## Relation to other work

[Issue 1545](https://github.com/OpenRSI-Foundation/physics-commons/issues/1545) constructs a sufficient lift by iterating unseeded commutator solves. Here (2)–(5) require no response convergence. Conditions (6) and the growth condition following (7) are additional restrictions, left unproved, on the seeded low-frequency spectrum or inverse costs. At the matched point $w=1/2$ a site shift and phase rotation already give $q_b=q_0$.

[De Roeck and Huveneers](https://arxiv.org/abs/1608.01815) discuss the avalanche mechanism. [Scocco et al.](https://arxiv.org/abs/2407.20985) estimate the propagation of thermalization for a bath coupled at the edge. [Molignini and Štrkalj](https://arxiv.org/abs/2607.21708) study an inclusion in a quasiperiodic chain. The present estimates concern a finite isolated seed with shared phase and infinite-temperature trace, independently of whether that seed thermalizes internally.

Run `python -I -B check.py` with NumPy. [Output](output.txt) tests filtered moment identities on small systems using a triangular time window, the inverse-cost inequality and the boundary partial trace. The finite checks do not test the infinite-chain stability hypotheses.
