# PC-3987 · Ranking coexisting dipolar clouds by their initial size accelerations

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003987/) · [Work log](log.md) · [Code](check.py) · [Output](check_output.txt)

**Partial result.** Two long-lived clouds at the same controls do not by themselves locate the first-order transition. I derive an energy comparison using three sudden changes on independent copies of each cloud. It needs the initial trap energy and second derivatives of the total mean-square radius. It does not require a resolved breathing eigenmode, full three-dimensional density reconstruction or a Gaussian profile. A fourth change tests whether fluctuation pressure is essential to positive stiffness under uniform dilation. The results assume the conservative, three-dimensional local Lee–Huang–Yang (LHY) extended Gross–Pitaevskii model.

**Published baseline.** [Schubert et al., Eq. (5), Secs. III.2 and IV.2, Figs. 3 and 5](https://arxiv.org/html/2601.22955v1) already give variational crossings near 4300 atoms for the tube at $45a_0$ and 2100 for the plane at $40a_0$, with metastable plane solitons extending to about 2500. Their full extended-Gross–Pitaevskii calculation gives crossings near 3000 and 1800 respectively and is a better starting point for searches. The labels III.2 and IV.2 denote the two bistability subsections, labeled III.B and IV.B in the [PDF](https://arxiv.org/pdf/2601.22955).

**What is added here.** Section 3 restricts their Eq. (5) to $r_\rho=r_z=2$ and re-evaluates the same model at Gaussian widths. The resulting 4506, 2120 and 2537 are restricted-model comparison values. Our contributions concern how to rank two clouds by controlled quenches, estimate the shift under residual confinement and budget finite-delay and measurement errors. The logarithmic trap-frequency slopes $-0.101$ and $-0.098$ are local sensitivities within this restricted example. The readout in Sections 1–2 applies independently of the Gaussian illustration, within its stated dynamical assumptions. No transition has been measured here.

## 1. An energy comparison without measuring kinetic energy

Take $N$ atoms in a harmonic potential, possibly zero in some directions. Initially the polarization is $z$. Use the parameters and local fluctuation term in [Schubert et al., Sec. II](https://arxiv.org/html/2601.22955v1). All energies below are **per atom**. Write

$$
 e=K+V+C+D_z+L,\qquad
 C=\frac{g}{2N}\int n^2,\qquad L=\frac{2\gamma_{\rm QF}}{5N}\int n^{5/2}.
$$

Here $\int n=N$, $K$ includes all gradient energy, $V=m\sum_i\omega_i^2\langle x_i^2\rangle/2$, $g=4\pi\hbar^2 a/m$ with $a>0$, and

$$
 \gamma_{\rm QF}=\frac{32g}{3}\sqrt{a^3/\pi}\,(1+b),\qquad b=\frac32(a_{\rm dd}/a)^2.
$$

$D_i$ is the dipole energy evaluated on this same density with polarization along $i$. Its Fourier interaction multiplier is $(4\pi\hbar^2a_{\rm dd}/m)(3k_i^2/k^2-1)$. Thus $D_x+D_y+D_z=0$ for any shape. Set $W=C+D_z$.

For $I=\langle|\mathbf r|^2\rangle$ define $Q=m\ddot I/2$. The virial identity reads

$$
 Q=2K-2V+3W+\tfrac92 L . \tag{1}
$$

Indeed the continuity equation gives $m\dot I/2$ as the symmetrized dilation momentum per particle. Its time derivative from Hamiltonian evolution is the derivative of the energy along $\Psi(\mathbf r)\mapsto e^{3s/2}\Psi(e^s\mathbf r)$ at zero. The four scale powers are $2,-2,3,9/2$, respectively, including the dipolar term by its homogeneous Fourier multiplier. This assumes sufficient decay, finite second moments and no losses or surface forces. Here “quasi-2D” describes the geometry of a **3D** field, not a strictly two-dimensional interaction law. For context, [the virial relations for dipolar gases](https://link.aps.org/pdf/10.1103/PhysRevResearch.3.013088) depend on the model and dimension.

At stationarity $Q=0$, so eliminating $K$ gives

$$
 e=2V-\tfrac12(W+\tfrac52L). \tag{2}
$$

Use matched copies of a stationary state. Keep the trap fixed. At the ideal sudden change the wavefunction is continuous and the couplings change instantaneously. On two copies rotate the polarization from $z$ to $x$ or $y$, respectively, holding $a$ fixed. The initial right-hand curvatures satisfy

$$
 Q_x=3(D_x-D_z),\quad Q_y=3(D_y-D_z),\quad D_z=-(Q_x+Q_y)/9 .
$$

Here the LHY coefficient is assumed orientation independent. On another copy leave the polarization along $z$ and switch $a\to\lambda a$. Define

$$
 R(\lambda)=\frac{\sqrt{\lambda}(\lambda^2+b)}{1+b},
 \qquad
 P(\lambda)=\frac{Q_\lambda}{3(\lambda-1)}
   =C+\frac32\frac{R(\lambda)-1}{\lambda-1}L . \tag{3}
$$

Choose $\lambda_*>1$ so that the secant slope in (3) equals $5/3$. Such a solution is unique for $b>5/7$. Indeed $R'(1)=1/2+2/(1+b)<5/3$ and $R''(x)=(15x^2-b)/(4(1+b)x^{3/2})$ changes sign at most once from negative to positive. Hence $R(x)-1-5(x-1)/3$ starts decreasing at one and eventually crosses zero once. Combining the three curvatures gives the comparison formula

$$
 \boxed{e=2V+\frac{Q_x+Q_y}{18}-\frac{Q_*}{6(\lambda_*-1)}} . \tag{4}
$$

The energy difference between compact and broad branches can now be measured at equal $N,a$ and trap. A sign reversal brackets a crossing if the branches persist continuously. A mismatch in their slopes there establishes a transverse crossing. To infer a ground-state transition one must also check local stability and exclude lower competing states. The energy ranking alone cannot do this.

If the density is mirror symmetric under $x\mapsto-x$, a single rotation to $(\hat x+\hat y)/\sqrt2$ suffices in place of the two transverse rotations. The cross term proportional to $k_x k_y$ integrates to zero, so $Q_{\rm diag}=(Q_x+Q_y)/2$. This still works for unequal transverse widths. Without that symmetry use the two rotations in (4).

For $^{166}\mathrm{Er}$ with $a_{\rm dd}=66.5a_0$ the prescribed scattering lengths are

| Geometry | Confined directions and frequency | Initial $a/a_0$ | $\lambda_*$ | Target $a/a_0$ |
|---|---|---:|---:|---:|
| Tube | $x,y$, 55 Hz | 45 | 2.47406 | 111.33 |
| Plane | $x$, 180 Hz | 40 | 2.91179 | 116.47 |

These are model targets. They do not assert access to a sufficiently rapid, lossless magnetic ramp. If the indicated value is inaccessible, two distinct positive contact changes with unequal secant slopes in (3) allow linear inversion for $C,L$ instead. Small slope differences amplify errors.

## 2. A pressure diagnostic and the motion of the crossing

Use a fourth copy at $\lambda=1/2$. With $s_0=(R(1/2)-1)/(-1/2)$,

$$
 L=\frac{P(\lambda_*)-P(1/2)}{5/2-3s_0/2},\quad
 C=P(\lambda_*)-\tfrac52 L,\quad K=V-\tfrac32 W-\tfrac94 L .
$$

A single scalar distinguishes two stabilization mechanisms in the example below. Compare the true stiffness $B=d^2 e/ds^2|_0$ along the dilation of Section 1 to a purely mean-field surrogate with the **same profile, kinetic and trap energies and first derivative along that path**. Matching the first derivative forces the surrogate interaction energy to be $W'=W+3L/2$, since its scale power is three. Consequently

$$
 B_{\rm MF}=4(K+V)+9W'=10V-2K,\qquad
 B=B_{\rm MF}+\tfrac{27}{4}L . \tag{5}
$$

If $B_{\rm MF}<0<B$, no such purely cubic mean-field model could have a local energy minimum at that profile. The fluctuation term is necessary in this comparison even after matching the pressure. Positive $B_{\rm MF}$ only passes a one-direction check. The surrogate need not be stationary under other deformations. Neither stiffness is asserted to be an isolated Bogoliubov mode.

There is also a branch test without a dynamical ramp. Write $\Delta$ for compact minus broad, and vary all confined frequencies by the same factor with scale $\omega$. At a smooth stationary branch, differentiation of $e$ uses only the explicit dependence at fixed normalized wavefunction, since its constrained variation vanishes. Thus

$$
 \partial_{\log N} e = W+3L/2,\qquad
 \partial_{\log\omega}e=2V,\qquad
 \partial_{\log a}e=C+R'(1)L .
$$

At equal energies (2) implies $G=\Delta(W+3L/2)=4\Delta V-\Delta L$. For $G\ne0$ the two logarithmic crossing slopes are

$$
 \frac{d\log N_c}{d\log\omega}=-\frac{2\Delta V}{G},\qquad
 \frac{d\log N_c}{d\log a}=-\frac{\Delta C+R'(1)\Delta L}{G} . \tag{6}
$$

In particular, for $\Delta V<0$ and $\Delta L>0$ the trap slope lies strictly between $-1/2$ and zero, irrespective of shape. The chemical-potential jump is $G$ because $\mu=\partial_N(Ne)$. These tests require the same couplings on both branches and the specified local LHY term. Changes to the effective low-dimensional equation of state can invalidate them.

One can also estimate the effect of weak residual confinement. Add a trap of frequency $\omega_{\rm res}$ along all nominally free directions and set $\rho=(\omega_{\rm res}/\omega)^2$. At a crossing of centered branches differentiable from $\rho=0^+$,
$$
 \left.\frac{d\log N_c}{d\rho}\right|_{0^+}
 =-\frac{m\omega^2}{2G}\,\Delta\sum_{i\ {\rm free}}\langle x_i^2\rangle .
$$
This follows from the same stationary derivative, now with a perturbation linear in $\rho$. Thus a compact branch with smaller free-axis radii and $G<0$ becomes favorable earlier upon adding residual confinement. The formula need not hold at a delocalization threshold with divergent radii.

## 3. Restricted re-evaluation of the published variational model

The source reports a pronounced breathing response for the tube crossover and difficulty identifying an analogous mode marker in the plane. Its two-dimensional transition is already predicted, including metastability. Here I calculate what the curvature comparison would read on a simpler family with a known energy, including an estimate of the precision required to assign the lower branch. This calculation does not improve the source's full eGPE thresholds.

Take length unit $\ell=\sqrt{\hbar/(m\omega)}$, energy unit $\hbar\omega$, time unit $1/\omega$. Write $\alpha=a/\ell$, $\beta=a_{\rm dd}/\ell$. For dimensionless coordinates take a normalized density proportional to $\exp(-\sum x_i^2/w_i^2)$, so each rms width is $w_i/\sqrt2$. Let $p=w_xw_yw_z$. The dimensionless static energy terms are

$$
 \begin{aligned}
 K&=\tfrac14\sum_i w_i^{-2},\qquad V=\tfrac14\sum_{i\ {\rm confined}} w_i^2,\\
 C&=\frac{N\alpha}{\sqrt{2\pi}p},\qquad
 D_i=\frac{N\beta(3P_i-1)}{\sqrt{2\pi}p},\\
 L&=\left(\frac25\right)^{5/2}\frac{128\sqrt\pi}{3}
    \alpha^{5/2}(1+b)
    \left(\frac{N}{\pi^{3/2}p}\right)^{3/2},\\
 P_i&=\frac p2\int_0^\infty
 \frac{dt}{(w_i^2+t)\sqrt{\prod_j(w_j^2+t)}}.
 \end{aligned}
$$

For $P_i$, average $k_i^2/k^2$ against the squared Fourier density. Insert $1/k^2=\int_0^\infty e^{-tk^2/2}dt/2$ and integrate the Gaussians. The $P_i$ sum to one. For the LHY term the factor $(2/5)^{3/2}$ from the volume integral multiplies the $2/5$ in the energy.

The following are numerical stationary points in these three widths, with $N$ treated continuously. Each lower fold is the appearance of the compact minimum on increasing $N$. Each upper fold is the disappearance of the broad minimum.

| Geometry | Lower fold | Crossing | Upper fold | $e$ at crossing | Index-one saddle excess there | Trap slope | Scattering-length slope |
|---|---:|---:|---:|---:|---:|---:|---:|
| Tube | 4252 | 4506 | 5160 | 0.76480 | 0.13925 | −0.10095 | 6.7333 |
| Plane | 1974 | 2120 | 2537 | 0.48187 | 0.13424 | −0.09825 | 5.0380 |

Relative to the rounded variational-model numbers of [Schubert et al.](https://arxiv.org/pdf/2601.22955), the differences are about $+5\%$ for the tube crossing, $+1\%$ for the plane crossing and $+1.5\%$ for the plane upper fold. These comparisons quantify sensitivity to the restriction and the limited precision of the published reference values. They do not measure experimental accuracy. In particular the entry 2537 is the upper soliton fold in the same restricted scan as the entry 2120.

For the residual trap the slopes with respect to $\rho$ are $-0.952$ and $-3.463$. Adding 5 Hz along the nominally free direction(s) gives linear estimates of 4470 and 2114 atoms. Reoptimizing the widths with this confinement gives 4475 and 2115. A finite trap can matter even when it changes the crossing only a little, since it can hold an otherwise unbound cloud. Verify localization in the limit of vanishing residual curvature.

In the plane both equal-energy states lie below the dilute transverse zero-point limit of $1/2$ in this ansatz. The broad state has widths $(0.944,2.194,7.557)\ell$ versus $(0.282,0.283,2.139)\ell$ on the compact branch. In the tube both energies are below the dilute limit of 1. This does not prove stability against arbitrary changes of shape or fragmentation. The variational saddle excess is a local energy difference, without a claim of a minimum escape barrier or a hysteresis lifetime.

Illustrative readouts for the curvatures and stiffnesses at the respective Gaussian crossings, all in units of $\hbar\omega$, are

| Geometry and branch | $Q_x$ | $Q_y$ | $Q_*$ | $Q_{1/2}$ | $B_{\rm MF}$ | $B$ |
|---|---:|---:|---:|---:|---:|---:|
| Tube compact | 206.21 | 206.21 | 196.39 | −58.47 | −17.05 | 12.29 |
| Tube broad | 7.927 | 7.927 | 6.361 | −2.092 | 1.339 | 1.576 |
| Plane compact | 122.94 | 122.49 | 151.33 | −33.03 | −12.47 | 9.976 |
| Plane broad | 1.828 | 0.675 | 1.182 | −0.302 | 1.556 | 1.581 |

Thus both compact solutions require positive extra curvature by (5). Their needed fluctuation pressure would be missed by comparing energies of the two preparations without resolving the contributions. For the broad plane solution, rotation toward the confined axis gives about 2.71 times the rotation response toward the other free axis. If that shape is observed, replacing these two responses by a single transverse one would cause a substantial bias.

## 4. Accuracy required for a sign test

Equation (4) involves large cancellations. Suppose each measured $V,Q_x,Q_y,Q_*$ has absolute error bounded by a fraction $\eta$ of its true magnitude, with the initial and final couplings exact. The error on the difference is at most $\eta$ times the sum over both branches of

$$
 2V+(|Q_x|+|Q_y|)/18+|Q_*|/[6(\lambda_*-1)] .
$$

The column $\eta_{\rm max}$ below divides the true model gap magnitude by that sum. Strictly smaller errors suffice to preserve its sign. This is a prospective tolerance for the stated synthetic clouds. For actual data, propagate absolute error intervals through (4) and check whether the resulting difference interval excludes zero.

There is an additional finite-delay cost. Assume initially real, current-free fields and constant post-quench parameters. Time-reversal symmetry makes the ensuing $I(t)$ even about zero if extended using that post-quench equation. Work in the dimensionless units of Section 3, so $Q=I''/2$. Use three matched delays $0,\tau,2\tau$ to form

$$
 \widehat Q=\frac{16 I(\tau)-I(2\tau)-15I(0)}{12\tau^2}.
$$

This cancels the quartic term. If $|I^{(6)}|\le M_6$ on the interval, Taylor's theorem bounds the bias by $M_6\tau^4/108$. An error at most $\delta I$ on each measured size moment contributes at most $8\delta I/(3\tau^2)$. A time-independent additive offset in the measured moment cancels in the curvature, though the absolute trap energy still needs calibration.

As a finite-delay test, add a quadratic phase to the Gaussian. The velocity is $\dot w_i x_i/w_i$ by continuity, giving flow kinetic energy $\sum_i\dot w_i^2/4$. Thus the trial equations after each quench are $\ddot w_i=-2\partial_{w_i} e_{\rm static}$ with initially zero width velocities. These equations estimate the **bias** below by direct propagation, without asserting a sixth-derivative bound for real clouds. Use $\tau=0.005$, i.e. 14.47 microseconds in the tube and 4.42 in the plane.

| Geometry | $N$ | $\Delta e$ | $\eta_{\rm max}$ | Bias in $\Delta e$ | $\delta I$ tolerance |
|---|---:|---:|---:|---:|---:|
| Tube | 4400 | 0.12337 | 0.293% | −0.00221 | $2.53\times10^{-6}$ |
| Tube | 4600 | −0.11511 | 0.224% | −0.00373 | $2.33\times10^{-6}$ |
| Plane | 2050 | 0.13248 | 0.563% | 0.00012 | $3.13\times10^{-6}$ |
| Plane | 2150 | −0.05927 | 0.204% | 0.00052 | $1.39\times10^{-6}$ |

The last column is a **separate** error budget assuming $V$ exact. It divides $|\Delta e|-|\text{bias}|$ by
$[16/(3\tau^2)]\,(1/9+1/[6(\lambda_*-1)])$, accounting for both clouds. Tolerances are rounded and refer to moments in units of $\ell^2$, not widths. They illustrate how even large quench signals can fail to resolve energy ordering. Fitting a longer record with a validated model may be preferable if these tolerances cannot be reached.

## 5. Numerical details and open experimental tests

Run `python -B -I -X utf8 check.py` in this directory. The standard-library program uses $m=166$ atomic mass units, $a_0=5.29177210903\times10^{-11}$ m and $\hbar=1.054571817\times10^{-34}$ J s. It sums the integral in $\log t$ from −50 to 50 with steps 0.5 and 0.25. In log widths $r_i=\log w_i$, the log derivative of the $P_z$ integrand with respect to $r_i$ is $u_i$ for $i=x,y$ and $3u_z-2$ for $i=z$, with $u_i=t/(t+w_i^2)$. Another derivative gives the Hessian.

The calculation seeks two minima by damped Newton iteration, checks positive definiteness there and bisects the energy difference. It also solves for stationary widths with zero Hessian determinant. At the two reported folds in each geometry a positive leading two-dimensional block leaves one null direction. The projected derivative of the gradient with respect to $\log N$ and the cubic derivative along the null direction are nonzero with the signs reported in the output. Expanding the projected stationary equation to leading order gives their combination $a\,\delta\log N+c\,\delta r_\parallel^2/2=0$. The signs distinguish the two types of fold. These are numerical local bifurcation checks. No exhaustive enumeration of extrema is claimed.

Refining quadrature changed the crossing and fold atom numbers by less than $10^{-5}$, with no implication of comparable physical precision. The checks compare (4) with direct energy, (5) with the Hessian along the dilation and (6) with new crossings at perturbed controls. Changing from eight to sixteen fourth-order Runge–Kutta steps per delay changed each tested finite-delay energy bias by less than $10^{-5}$.

Experimentally one would still need to demonstrate reproducible long-lived branches under identical controls, negligible free-axis trapping, loss and heating during readout, the absence of an appreciable initial drift, and an interaction change fast on shape timescales while retaining the assumed effective equation. The LHY response immediately after a sudden change is a modeling assumption. [The lecture notes on quantum mixtures](https://arxiv.org/pdf/2603.17745) discuss sensitivity to corrections near mean-field cancellation. Residual confinement, spin dynamics during rotations, finite-range corrections and a different low-dimensional fluctuation law could all change this protocol. No unambiguous realization of a 2D bright soliton or measurement of a coexistence window follows from this restricted comparison.
