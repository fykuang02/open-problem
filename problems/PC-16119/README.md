# PC-16119 · Fractional and ordinary density fluctuations with one surviving field

**Partial result for a weak stochastic perturbation.** In an interacting file of equal rods I derive the joint law of equilibrium density counts and time-integrated number currents at finitely many points and times. Velocity refreshment breaks all velocity-population conservation except number. The same remaining density supports three different long-scale behaviors, distinguished by the frequency of the slowest collisions. These are fractional diffusion, ordinary diffusion and a translation-invariant crossover with an explicit Fourier symbol. There is also a shorter kinetic regime in which density alone is not Markov.

## 1. Model and scales

Rod length is $a>0$ and the stationary center spacings have law $a+\operatorname{Exp}(\nu)$ with rate $\nu>0$. Write
$$
 B=1+a\nu,\qquad \rho=\nu/B,\qquad \chi=\nu/B^3 .
$$
At equilibrium the velocities are independent and uniform on $[-1,1]$, with law $M$. Between elastic contacts a rod moves at its velocity $v$. Contacts exchange velocities. Independently, each velocity is refreshed at rate $g\lambda_h(v)$ according to
$$
 \lambda_h(v)=|v|^\alpha+h,\qquad
 \pi_h(dv)=\lambda_h(v)M(dv)/m_h,\qquad m_h=\int\lambda_h\,dM,\qquad
 \alpha>3,\quad 0\le h\le 1.
$$
Each refresh draws from the rate-weighted law $\pi_h$. The transition measure $M(dv)\lambda_h(v)\pi_h(dw)$ is symmetric, and the generator in units of $g$ is $\lambda_h(v)(\int f\,d\pi_h-f(v))$ on velocity functions. Its only zero modes in $L^2(M)$ are constants. When $h=0$ one can assign rate $g$ at $v=0$ to eliminate a null-set absorbing velocity without changing any result. On rings the uniform ordered positions with hard core and independent $M$ marks are invariant by flux matching at contacts and by the refresh rule. Uniform remaining gaps on the simplex tend locally to exponential gaps at fixed density (their joint survival probability for fixed gaps with required sum $b$ is $(1-b/\text{free length})^{N-1}$). A uniform observation point gives the length-biased central gap. For any finite list of rank thresholds at fixed times, bounded speed limits relevant crossings to bounded intervals in compressed coordinates. The number of ranks needed to cover them is tight in the ring limit by finite-gap convergence and divergence of partial sums of positive exponential gaps. Thus the stationary ring limit applies to the infinite file.

Define
$$
 \beta=\frac{\alpha+1}{\alpha-1}\in(1,2),\qquad
 D(h)=\int_0^1 \frac{v^2}{v^\alpha+h}\,dv\quad(h>0).
$$
Use space $B\ell y$ and time $S\tau/g$, where $\ell=R/g$. We let $g\downarrow0$. Apart from the kinetic row, take $R\to\infty$ with no further relation to $g$. The following displacement processes $Z$ specify the limiting density and current correlations in Section 2.

1. **Kinetic.** For $R=S=1$ and fixed $h$, put $Z_\tau=\int_0^\tau v(u)\,du$ for the stationary velocity process in units $g=1$.
2. **Fractional and crossover.** Suppose $hR^{\alpha/(\alpha-1)}\to H\in[0,\infty)$ and $S=R^\beta$. Then $Z$ has stationary independent increments, with
$$
 \mathbb E e^{iz Z_\tau}=e^{-\tau\Psi_H(z)},\qquad
 \Psi_H(z)=\int_0^\infty
 \frac{(H+x^\alpha)z^2x^2}{(H+x^\alpha)^2+z^2x^2}\,dx .\tag{1}
$$
At zero floor $\Psi_0(z)=c_\alpha|z|^\beta$, with
$$
 c_\alpha=\int_0^\infty\frac{y^\alpha}{1+y^{2\alpha-2}}\,dy .
$$
3. **Ordinary diffusion.** When $hR^{\alpha/(\alpha-1)}\to\infty$, set $S=R^2/D(h)$. Then $Z$ is Brownian motion with variance $2\tau$. This includes fixed $h>0$, giving physical collective diffusivity $B^2D(h)/g$.

For $h\downarrow0$, the matching scales ($H=1$) are
$$
 X_c=\frac{B}{g}h^{-(\alpha-1)/\alpha},\qquad
 t_c=\frac{1}{g}h^{-(\alpha+1)/\alpha}. \tag{2}
$$
For example $h$ may itself be a positive power of $g$. At fixed $H>0$ the symbol is quadratic at small $z$ with coefficient $\int_0^\infty x^2/(H+x^\alpha)\,dx$, and behaves as $c_\alpha|z|^\beta$ at large $|z|$. The former follows by domination and the latter by $x=|z|^{1/(\alpha-1)}y$ in (1). Also $\Psi_H(z)=H^{1+1/\alpha}\Psi_1(zH^{-(\alpha-1)/\alpha})$. This is a continuous crossover. The fixed perturbations $h=0$ and $h>0$ already give distinct exponents for identical equilibrium and conserved fields. A purely Hamiltonian perturbation, shock formation and hydrodynamic limits away from equilibrium are outside the theorem.

## 2. Joint density and current limit

Label physical centers so that initially $x_0<0<x_1$. Write $N(x,t)$ for the last label at or left of $x$ at time $t$. Then differences in space are center counts and the net number transported to the right past $x$ from $t_1$ to $t_2$ is $N(x,t_1)-N(x,t_2)$. At any finite set of observations,
$$
 \frac{N(B\ell y,S\tau/g)-\nu\ell y}{\sqrt{B\ell}}
 \ \Longrightarrow\ \mathcal H(y,\tau)
$$
jointly with moments of all finite orders. The field is centered Gaussian with covariance
$$
 \mathbb E[\mathcal H(y,\tau)\mathcal H(y',\tau')]
 =\frac{\chi}{2}\left[
 \mathbb E|y-Z_\tau|+\mathbb E|y'-Z_{\tau'}|
 -\mathbb E|y-y'-(Z_\tau-Z_{\tau'})|
 \right]. \tag{3}
$$
Thus the spatial derivative gives equilibrium density fluctuations of static intensity $\chi$. Its two-time covariance, in the distributional sense or by taking interval differences, is $\chi$ times the law of a displacement over the elapsed time. In rows 2 and 3 this defines a stationary Gaussian Markov density field with Fourier covariance $\chi e^{-|\tau-\tau'|\Psi(z)}$, $\Psi(z)=\Psi_H(z)$ or $z^2$. Indeed the kernels compose by independent increments, so the Gaussian regression residual against the current density is orthogonal to its whole past. In the kinetic row the Fourier multiplier starts as $1-z^2 \tau^2\int v^2 dM/2+o(\tau^2)$ at fixed $z$, by symmetry, bounded speed and bounded collision probability $O(\tau)$. It fails the semigroup law, so that field cannot be Markov by itself.

For the normalized integrated current at the origin the variance is $\chi\,\mathbb E|Z_\tau|$ and the increments are stationary. At $H=0$ this gives
$$
 \frac{2\chi}{\pi}\Gamma(1-1/\beta)(c_\alpha\tau)^{1/\beta},
$$
by integrating $2(1-e^{-\tau\Psi_0(z)})/(\pi z^2)$ over $z>0$ (the absolute-value Fourier identity, obtained by integration by parts and the exponentially regularized sine integral). Hence the current has fractional Brownian finite-dimensional laws with Hurst exponent $1/(2\beta)$, compared with $1/4$ in the diffusive row. For $\alpha=5$ the stable coefficient is $\pi/(4\sqrt2)$, by substitution $u=y^2$ and elementary partial fractions, and the unit-time current variance is about $1.15228\chi$.

## 3. One free trajectory

First remove $g$ by scaling time and displacement. Let $X(t)=\int_0^t v(u)\,du$ with $g=1$ in stationarity. We claim $X(S\tau)/R\Rightarrow Z_\tau$ in finite-dimensional distributions, with uniformly integrable absolute values. Row 1 is immediate.

After the first refresh, successive flights have i.i.d. pairs
$$
 T=E/\lambda_h(v),\qquad W=vT,\qquad v\sim\pi_h,\quad E\sim\operatorname{Exp}(1)
$$
with independent $v,E$. For $n=\lfloor m_h S\tau\rfloor$ use first a deterministic sum of $n$ such $W$'s. Its exponent is controlled by
$$
 m_h S\left(1-\mathbb E e^{izW/R}\right)
 = S\int_0^1 \frac{\lambda_h(v) z^2v^2}{R^2\lambda_h(v)^2+z^2v^2}\,dv . \tag{4}
$$
In row 2 set $v=R^{-1/(\alpha-1)}x$. This gives (1) in the limit by domination by a constant on $[0,1]$ and $z^2x^{2-\alpha}$ above one, including continuity at $z=0$. In row 3, $\sup_v |v|/(R\lambda_h(v))\le C/(Rh^{1-1/\alpha})\to0$, so (4) tends to $z^2$. In both cases $S\to\infty$ (for small $h>0$, $D(h)\asymp h^{3/\alpha-1}$ by rescaling). Taking powers of the characteristic function proves convergence for deterministic blocks and hence the specified independent-increment finite-dimensional limits.

The first residual duration in stationarity has tail $\int e^{-\lambda_h t}\,dM\le C(1+t)^{-1/\alpha}$, so divided by $S$ it vanishes in probability. The fresh flight times have means $1/m_h$ bounded above and below, and uniformly integrable tails since
$$
 \mathbb E[T\mathbf1_{T>u}]=m_h^{-1}\int(1+u\lambda_h)e^{-u\lambda_h}dM
 \le C(1+u)^{-1/\alpha}.
$$
A weak law for the triangular rows follows by truncating at a fixed level, using the variance bound there and removing the truncation. Applying it before and after the deterministic count shows that the number of completed fresh flights at $S\tau$ differs from $n$ by $o_{\mathbb P}(S)$.

To replace the count in the reward sum, in row 2 use for $u\ge1$
$$
 \mathbb P(|W|>u)=m_h^{-1}\int_0^1\lambda_h(v)e^{-u\lambda_h(v)/v}dv
 \le C u^{-1}\int_0^1 v e^{-uv^{\alpha-1}/2}dv\le C u^{-\beta}.
$$
By symmetry the rewards truncated at magnitude $xR$ remain centered, with second moments bounded by $C(xR)^{2-\beta}$ for $xR\ge1$. The maximal probability that an absolute partial sum of up to $m$ rewards exceeds $xR$ is bounded by $C m (xR)^{-\beta}$ by a union bound and the $L^2$ martingale maximal inequality. In row 3 use $C m D(h)/(xR)^2$ instead, from $\mathbb EW^2=2D(h)/m_h$. Applying these over $\delta S$ terms on either side of $n$ and sending $\delta$ to zero proves the replacement, with no independence assumption on the random count.

The initial segment and the final unfinished flight have total expected absolute displacements bounded by
$$
 C\int_0^1 v\min(S\tau,1/\lambda_h(v))\,dv .
$$
This uses the residual time at the start and age at the end, each exponential at the conditional rate given velocity, by stationary reversibility. In row 2 the bound is $O_\tau(S^{1-2/\alpha})=o(R)$, and in row 3 it is $O(h^{2/\alpha-1})=o(R)$. Finally, the number of jumps is dominated by a rate-two Poisson count. The event of more than $C_\tau S$ jumps has exponentially small probability for sufficiently large $C_\tau$, and on it $|X(S\tau)|\le S\tau$. Otherwise the maximal bounds with $m=\lceil C_\tau S\rceil$ give integrable tails after division by $R$, since $\beta>1$. This proves the claimed uniform integrability, also for differences at two times.

## 4. Returning to physical rods

Contract the file to points $u_i=x_i(0)-ai$. Give them independent free velocity histories, sort their final free positions into ranks and add $ai$ back to rank $i$. At a crossing, sorting exchanges velocities. Because the refresh rate depends only on current velocity, switching the identities of the rods receiving future random increments preserves the Markov dynamics. Bounded speed ensures ranks relative to the initial labeling are well defined on finite windows.

Write $C(y,t)$ for the last free rank at or left of $y$. It is the sum over paths of their final indicator of being at or left of $y$ minus their initial indicator of having label at most zero. For an ideal free Poisson cloud of intensity $\nu$ use instead the initial indicator of being at or left of zero. These two constructions can be coupled so all their counts differ by at most one random variable with an exponential tail, independent in law of the observation scales. Indeed, the physical gap straddling zero has the length-biased law of $a+\operatorname{Exp}(\nu)$ and the origin is uniform within it. Conditional on the gap endpoints, the free points outside $[u_0,u_1]$ form two Poisson half-lines, with independent marks. Use the same cloud there, add the two endpoints, and account also for any discrepancy in the initial split. The discrepant number is bounded by a constant plus a constant times the Poisson count inside the interval spanning $u_0,u_1,0$, which has a random length with an exponential tail independent of the initial ideal cloud. This argument also controls velocity marks recursively since free paths are independent.

For the ideal cloud, at observation $(y,\tau)$ the count at $(\ell y,S\tau/g)$ integrates
$$
 f_{y-X(S\tau)/R}(p),\qquad f_b(p)=\mathbf1_{p\le b}-\mathbf1_{p\le0}
$$
against a marked Poisson measure, with $p$ initial free position divided by $\ell$, intensity $\nu\ell\,dp$ and marks the entire independent paths. Its mean is $\nu\ell y$. The identity
$$
 \int f_b f_d\,dp=(|b|+|d|-|b-d|)/2
$$
gives the covariance of the centered counts divided by $\sqrt{\ell}$, converging by Section 3 to (3) with $\nu$ replacing $\chi$. Their joint Gaussian limit follows by expanding the centered Poisson characteristic exponent to second order. For any fixed linear combination the integrand before division by $\sqrt\ell$ is bounded and the expected support length is bounded by the displacement first moments and the fixed observation positions. Thus the cubic remainder is $O(\ell^{-1/2})$. The same convergence holds for observation coordinates tending to the specified $y$'s.

For integer $m$, sorting gives the exact equivalence
$$
 N(B\ell y,t)\ge m\quad\Longleftrightarrow\quad
 C(B\ell y-am,t)\ge m .
$$
Take $m=\lceil\nu\ell y+z\sqrt{B\ell}\rceil$. The free threshold is $\ell y-az\sqrt{B\ell}+O(1)$ and the free count centered by its ideal mean must exceed $B z\sqrt{B\ell}+O(1)$. Applying this simultaneously to upper-orthant events gives (3), with the deterministic anchor $(0,0)$ treated separately. For $|z|\ge1$ the total mean of the two Poisson crossing counts at this shifted cut is bounded by $C(\ell+|z|\sqrt\ell)$ from the same first-moment estimate. The centered count has tail at deviation $u$ bounded by $2\exp[-c\min(u^2/[C(\ell+|z|\sqrt\ell)],u)]$ by using the bounded-jump exponential moment at tilt at most one with either sign. Taking $u$ a small constant times $|z|\sqrt\ell$ and including the coupling discrepancy gives a uniform exponential tail in $|z|$ for the physical fluctuations (use the opposite threshold for the lower tail). This proves convergence of joint moments.

## 5. Comparison and independent checks

[Lopez-Piqueres and Vasseur](https://arxiv.org/pdf/2211.08496) and [Powdel](https://arxiv.org/pdf/2604.21553) consider sign flips preserving all speeds. [Ben Abdallah, Mellet and Puel](https://www.math.umd.edu/~mellet/publi/degenerate_final.pdf) analyze anomalous kinetic limits with degenerate frequency. The fractional kinetic mechanism and rod sorting are established ideas. Our [PC-16122, #7436](https://github.com/OpenRSI-Foundation/physics-commons/issues/7436) concerns current generating functions with a finite, gapped velocity set. Here it is the shrinking collision floor and its effect on joint density and integrated current fluctuations that matter. See also [Doyon et al.](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/322160147/PhysRevX.15.010501.pdf), [Biagetti et al.](https://arxiv.org/pdf/2408.00593) and [Santra, Łebek and Panfil](https://arxiv.org/pdf/2603.02158) for broader weak-breaking questions and other kinetic descriptions.

Run `python -B -I -X utf8 check.py` with SciPy. An independent check uses the exact transform
$$
 \int_0^\infty e^{-p\tau}\mathbb E_M e^{izX(S\tau)/R}\,d\tau
 =\frac1S\left[
 \left\langle\frac1A\right\rangle+
 \frac{\langle\lambda_h/A\rangle^2}{m_h-\langle\lambda_h^2/A\rangle}
 \right],\quad A=p/S+\lambda_h-izv/R ,
$$
where brackets are uniform velocity averages. Conditioning on the first flight gives the unscaled resolvent $u(v)=(1+\lambda_h(v)\int u\,d\pi_h)/A(v)$, yielding the displayed formula. The code integrates its real form with the denominator combined before quadrature to avoid cancellation. It compares to $1/(p+\Psi(z))$ for $p=0.6,z=1.3$ and checks the shifted rank identity by enumeration. See [output](check_output.txt). Convergence of the transform at zero floor is slow. No convergence rate for the full fluctuation law is inferred.
