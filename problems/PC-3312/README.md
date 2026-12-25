# PC-3312. Counting thermal scattering zeros and testing the bare soliton gas

**Partial result.** I compute an abundance and a consistency test at the specified $J=1,\lambda=1/2,\beta=1$. The labels are instantaneous scattering data of the Ishimori reference problem applied to the actual thermal snapshots. There is no assumption that these labels persist under the perturbed dynamics. I obtain an explicit large-magnetization tail, and an obstruction to using that tail with independent unscreened moments. I do not compute the perturbed scattering lifetimes, autocorrelation or crossover time.

Compare [the simulation problem](https://arxiv.org/abs/2205.03858), [soliton diagnostics and one-pulse conventions](https://arxiv.org/pdf/2207.08866#page=7) and [kinetics under another deformation](https://arxiv.org/abs/2402.18662). In particular a lifetime measured for a different perturbation is not used here.

## 1. Thermal law and observable

In the infinite zero-field equilibrium measure the spins are a stationary Markov chain with the uniform one-spin marginal. This follows by integrating the rotationally invariant bond kernel from the endpoints, with uniqueness also following from strict positivity of its two-step kernel. Conditional on the current spin the azimuth is uniform, while
$$
 U=(1+\mathbf S_j\cdot\mathbf S_{j+1})/2,\qquad
 f_U(u)=u e^u,\quad 0<u<1 .
$$
Indeed the Boltzmann weight relative to uniform orientation is proportional to $u e^u$ and the integral is one. Write
$$
 \rho=2\mathrm e-5,\qquad
 \chi=\sum_j\langle\mathbf S_0\cdot\mathbf S_j\rangle
 =\frac{1+\rho}{1-\rho}.
$$
The correlations are $\rho^{|j|}$ by conditional expectation since $\mathbb E U=\mathrm e-2$.

Let $P_j=(I+\mathbf S_j\cdot\boldsymbol\sigma)/2$ be the spinor projector, $s_j$ a unit vector in its range, and $L_j(z)=P_j+z(I-P_j)$. On $N$ sites count zeros with multiplicity of
$$
 A_N(z)=s_N^\dagger L_{N-1}(z)\cdots L_2(z)s_1.
$$
The end spins thus define the constant leads. Phases do not affect zeros. A zero in the disk matches a solution entering in the first spin direction to one decaying into the last lead. For $z=\exp(-s+i\theta)$ in the open disk put
$$
 M(z)=\frac{2\sinh s}{\cosh s-\cos\theta}
 =2\frac{1-|z|^2}{|1-z|^2}.
$$
Denote by $\nu_N$ the expected counting measure divided by $N$. The result is
$$
 \lim_{m\to\infty} m^2\lim_{N\to\infty}\nu_N\{M>m\}=\frac{2\chi}{3}. \tag{1}
$$

**Calibration.** Here is a direct check of this choice of mark. Take $A=\cosh s$, $B=\sinh s$, $T=B/(A-\cos\theta)$, $X_{j+1}=X_j+s$, $\eta_{j+1}=\eta_j+\theta$. In the convention $\dot{\mathbf S}_j=\mathbf S_j\times\sum_{k=j\pm1}\mathbf S_k/(1+\mathbf S_j\cdot\mathbf S_k)$ for the unperturbed chain, let $\dot X=-B\sin\theta$, $\dot\eta=A\cos\theta-1$. A single pulse is
$$
 S_j^+=T e^{i\eta_j}\big(\operatorname{sech}X_j-e^{i\theta}\operatorname{sech}X_{j+1}\big),
 \quad S_j^z=1-BT\operatorname{sech}X_j\operatorname{sech}X_{j+1}.
$$
These formulas follow by substitution (use $\cosh(X+s)=A\cosh X+B\sinh X$). The magnetization deficit telescopes to $2T$ and the center speed is $B\sin\theta/s$. The ratio of lower to upper spinor components $-e^{X_j+i\eta_j}$ is carried by $L_j(z)$ to $-e^{X_{j+1}+i\eta_{j+1}}$, by direct multiplication. It tends to 0 on the left and has diverging modulus on the right. This fixes the decaying spectral parameter. The mark is the pulse deficit in a polarized vacuum. Its value as a dressed moment in a thermal state is a separate issue.

## 2. A radial potential

Start with the ray $s_1$. Before applying $L_j$ let $Y_j\in[-1,1]$ be the dot product of its normalized Bloch vector with $\mathbf S_j$. The log norm increment and the new dot product relative to that same spin are
$$
 g_s(y)=-s/2+\tfrac12\log(\cosh s+y\sinh s),\qquad
 D_s(y)=\frac{y+\tanh s}{1+y\tanh s}.
$$
The azimuthal phase of $z$ rotates the output ray around the spin axis. The next spin has uniform relative azimuth, independent of the past given the current spin. Thus $Y_{j+1}$ has the law of the cosine with the new axis of a vector with old cosine $D_s(Y_j)$. In particular the transition is independent of $\theta$. For any such vector the conditional density of its cosine $y'$ relative to the uniform law $dy'/2$ is the azimuthal average of
$$
 f_U\left(\frac{1+w y'+\sqrt{1-w^2}\sqrt{1-y'^2}\cos\varphi}{2}\right),\qquad w=D_s(Y_j).
$$
It lies between $1/4$ on $|y'|\le1/2$ and a global upper bound $\mathrm e$ (the lower bound there uses $f_U(u)\ge u$). Hence there is uniform Doeblin contraction. The terminal log projection has uniformly bounded absolute mean by the upper bound and integrability of $\log((1+y')/2)$. The expected log modulus is exactly radial at finite size, and
$$
 \frac1N\mathbb E\log|A_N(e^{-s+i\theta})|
 \longrightarrow G(s)=\int g_s(y)\,\pi_s(dy),
$$
where $\pi_s$ is the unique invariant cosine law. This holds for positive and negative $s$ near zero.

The kernel is smooth in $s$ in the total-variation operator norm near zero. For instance expand $f_U$ in its entire power series before azimuth averaging. Odd powers of the transverse cosine vanish and even powers replace the square roots by integral powers. The series converges locally uniformly even for complex $w$ near $[-1,1]$ by the exponential series. The invariant law is smooth by inverting one minus the transition on zero-mass measures by its contraction series. At $s=0$ it is uniform by isotropy. The mean $\bar y_s$ satisfies
$$
 \bar y_s=\rho\int D_s(y)\,\pi_s(dy)
 =\rho(\bar y_s+2s/3+O(s^2)).
$$
Expanding $g_s$ therefore gives
$$
 G(s)=-s/2+\frac{\chi}{6}s^2+O(s^3).
$$

## 3. From the potential to counts

The distributional Laplacian of the log modulus of a polynomial is $2\pi$ times its zero measure. One can take expectation on compact annuli by the uniform log bounds above. Equivalently, Jensen's formula gives $G_N''(s)$ as the radial zero law in the variable $s=-\log|z|$ for $G_N=N^{-1}\mathbb E\log|A_N|$. Radial invariance of the expected zeros follows from the same Laplacian identity. Local boundedness and pointwise convergence give weak convergence against compactly supported tests on the cylinder, with limiting density
$$
 G''(s)\,ds\,\frac{d\theta}{2\pi},\qquad G''(0)=\chi/3.
$$
Consequently the density is continuous across the unit circle and there is no atom there. The region $M>m$ is a disk tangent at 1, of center $m/(m+2)$ and radius $2/(m+2)$ in the complex plane. For large $m$ it lies in the annulus just analyzed and its boundary has zero limiting measure. In coordinates $(ms,m\theta)$ it tends to the disk of radius 2 centered at $(2,0)$, proving (1).

As a further **bare** benchmark the integral of the absolute reference speed over this region has
$$
 \lim_{m\to\infty}m^3\lim_{N\to\infty}
 \int_{M>m}\left|\frac{\sinh s}{s}\sin\theta\right|\,d\nu_N
 =\frac{16\chi}{9\pi}.
$$
Indeed the integral of the absolute second coordinate on that scaled disk is $32/3$. This is a crossing-rate prediction only in a freely translating marked gas.

## 4. Why independent bare pulses fail

Suppose one assigns independent isotropic directions to the marks, with integrated moment of magnitude $M$ for each, and adds an uncorrelated background of nonnegative variance. At zero momentum the predicted single-component susceptibility from marks $m_0<M\le B_0$ alone then grows as
$$
 \frac13\int_{m_0<M\le B_0} M^2\,d\nu
 =\left(\frac{4\chi}{9}+o(1)\right)\log B_0
$$
by (1) and integration by parts at fixed large $m_0$. This contradicts the exact $\chi/3$. Finite lifetimes alone in such a model do not repair the equal-time sum rule. Screening, correlations, reduced occupancy of propagating objects among the zeros, or another change in the assignment is necessary. The calculation gives a test for kinetic closures without assuming that scattering data remain invariant when $\lambda=1/2$.

## Reproduction

Run `python -IB check.py` with NumPy. It checks the pulse equation with the stated time normalization and transfer zero, then computes the cosine stationary law by independent quadrature and checks the curvature against $\chi/3$. No simulation fit enters (1).
