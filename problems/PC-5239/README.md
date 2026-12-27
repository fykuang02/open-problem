# PC-5239 · Axial curvature can raise or lower the energy of a centrally pinned bubble

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005239/) · [Research log](log.md) · [Interval test](check.py) · [Output](check_output.txt)

**Partial result.** In the radially averaged, fixed-density, phase-locked spin model I find two different moments controlling the response to a weak harmonic trap. The second moment changes the activation energy of the centered saddle. The zeroth lifts its translation mode. At the same scaled distance 0.06 from the central spinodal, increasing the scaled Rabi frequency from 0.10 to 0.30 changes the former response from negative to positive while the latter stays positive at both points. This prediction concerns the static saddle in a prescribed core of the cloud. It does not give the fitted decay time.

[Cominotti et al.](https://arxiv.org/pdf/2504.03528) report the thermal protocol and the density profiles. [Rozas Garcia and Hofmann](https://arxiv.org/pdf/2512.20734) compute the homogeneous energy and determinant and use a local rate integral and a domain growth approximation in a trap, Eqs. (49)–(52). Here the variation of detuning, anisotropy and line density **across a single critical droplet** enters its stationary energy. No priority claim is made for the homogeneous quadrature.

## 1. Model and observable

Use $x=X/\xi_s$ for physical axial coordinate $X$ and set
$$
 a=r^{1/3},\qquad s=\sqrt{1-a^2},\qquad
 d=\delta_f/(|\kappa|n),\qquad h=d+s^3,\qquad
 \chi=\frac{g_{\downarrow\downarrow}-g_{\uparrow\uparrow}}{2\hbar|\kappa|}.
$$
Take $0<r<1$, $0<h<s^3$. Here the detuning includes the central collisional shift and $\delta_c/(|\kappa|n)=-s^3$ is the **local homogeneous** spinodal. A shift in the experimental calibration of $\delta_c$ is not incorporated. The central densities and the bare detuning are held fixed under radius changes. Write $\eta=(\xi_s/R_x)^2$, $q=\eta x^2$, $f=1-q$. In a transverse Thomas–Fermi parabola the line density scales as $f^2$, since both transverse area and peak density scale as $f$. The ratio of the transverse integrals of density squared and density scales as $f$ and equals $n f$. This gives a local scaled detuning $d-\chi q$.

Let $z=\sin\theta$ be polarization, $|\theta|<\pi/2$. Freeze the relative phase to zero, neglect changes in total density induced by the spin texture, and make the spinor independent of transverse position. In units $E_*=\hbar|\kappa|n\, n_{\rm 1D}\xi_s/2$ the functional is
$$
 \mathcal{F}_\eta[\theta]=\int_J f^2\left[
 \tfrac12(\theta')^2 + U(\theta)+q G(z)\right]dx,
\quad U=-z^2/2-r\cos\theta-dz,\quad G(z)=z^2/2+\chi z.       \tag{1}
$$
Indeed the normalized real spinor has derivative norm $|\partial_X\theta|/2$. The kinetic energy per particle is $\hbar^2(\partial_X\theta)^2/(8m)$. Expanding the contact interactions gives the spin-dependent terms $\hbar\kappa n f z^2/4$ and the shift of the linear field. The other terms are the coherent coupling and bare detuning. This fixes the factor of two in the requested ratio. The sodium lengths in [Cominotti et al., p. 4 and Appendix discussion of calibration](https://arxiv.org/pdf/2209.13235) give nominal $\chi=-1$. The sensitivity interval below is a choice for testing robustness, not an experimental confidence interval.

Take any fixed $0<\ell<1$ and $J=[-\ell/\sqrt{\eta},\ell/\sqrt{\eta}]$. Fix both ends at the local high-polarization minimum $m(q)$ in angle coordinates. Assume $\chi\le -s$. This ensures the branch is smooth with strictly positive curvature throughout the core. Indeed for $f>r$, differentiating $-fz+r z/\sqrt{1-z^2}$ in $z$ locates the spinodal. The distance above it is
$$
 d-\chi q+(f^{2/3}-r^{2/3})^{3/2},
$$
whose derivative is $-\chi-\sqrt{1-(r/f)^{2/3}}\ge0$. At $f=r$ the effective detuning is therefore positive, and stays positive as $f$ decreases further, where the potential is convex in $z$. Compactness gives a uniform gap for the chosen core.

## 2. The two moments

Let $\theta_m=m(0)$, $z_m=\sin\theta_m$, $b=\cos\theta_m$, $p=r/b$, $\lambda=p-b^2$, $k=\sqrt{\lambda}$, $c=\sqrt{p(1-p)}$. Equivalently $r<b<a$ and $d=(r/b-1)\sqrt{1-b^2}$. The latter right-hand side is strictly decreasing on this interval. The homogeneous critical profile is
$$
 \theta_b(x)=\theta_m-2\arctan t(x),\qquad
 t(x)=\frac{\lambda}{b z_m+c\cosh(kx)} .                    \tag{2}
$$
For verification, the first integral is $\theta_b'^2=2(U(\theta_b)-U(\theta_m))$. Substituting the half-angle variable yields
$$
 t'^2=t^2\{\lambda-2 b z_m t+(p-z_m^2)t^2\}.
$$
The discriminant identity $b^2z_m^2-(p-z_m^2)\lambda=p(1-p)$ gives (2). The first positive turning point occurs before the lower stable minimum since that minimum has lower energy. This profile has one stationary point at finite $x$.

Set $z_b=\sin\theta_b$, $W=\theta_b'^2$ and
$$
 E=\int_{\mathbb R}W\,dx,\qquad
 I_j=\int_{\mathbb R}x^j\left[-2W+G(z_b)-G(z_m)\right]dx,\qquad j=0,2.  \tag{3}
$$
The first integral identifies $E$ with the homogeneous excess energy in units $E_*$. The first term inside $I_j$ differentiates the **line density** in (1). The second term differentiates the two local fields.

**Claim.** For each fixed set of parameters as above and sufficiently small $\eta>0$ there is a local minimum close to $m(q)$ and a centered stationary droplet close to $m(q)+\theta_b-\theta_m$. Their energy difference, divided by the denominator in the problem, is
$$
 \mathcal{B}=\frac{s^{3/4}}{2h^{5/4}}\left[E+\eta I_2+O(\eta^{3/2})\right].      \tag{4}
$$
The eigenvalue descending from translation, for the Hessian of (1) in unweighted $L^2(dx)$, is
$$
 \lambda_{\rm tr}=2\eta I_0/E+O(\eta^{3/2}).                      \tag{5}
$$
If $I_0>0$ this droplet has precisely one unstable direction. If $I_0<0$ it has two. Other saddles and edge nucleation are not excluded.

## 3. Justification for a growing core

Write $M(x)=m(\eta x^2)$. For a bounded displacement $y$, start with $P_y=M+v_y$ where $v_y=\theta_b(x-y)-\theta_m$, smoothly cut off to zero within a unit distance of the endpoints. The cutoff costs exponentially little in $1/\sqrt\eta$. Let $\phi_y=\partial_y v_y$. All estimates for varying $y$ below also hold after up to two $y$ derivatives.

The $L^2$ norm of the Euler residual at $M$ is $O(\eta^{3/4})$. Indeed its only term is $-(f^2 M')'=O(\eta)$ over length $O(\eta^{-1/2})$. At $P_y$ the additional residual is $O(\eta)$ in $L^2$, because the homogeneous droplet solves its equation and all remaining differences against $v_y$ and its derivatives are bounded by $\eta$ times a polynomial in $|x|$ times a decaying exponential.

At $M$ the Dirichlet Hessian is uniformly positive by Section 1. At $P_y$ the Hessian restricted as a quadratic form to $\phi_y^\perp$ is uniformly invertible with one negative direction. Here are details of the uniformity. The whole-line central operator $-\partial_x^2+U''(\theta_b(x-y))$ has limiting potential $\lambda>0$. Its translation eigenfunction at zero has just one node, so the one-dimensional oscillation theorem gives precisely one negative eigenvalue and a simple zero. Testing with a cut-off negative eigenfunction projected off $\phi_y$ retains a uniformly negative Rayleigh quotient. On the additional orthogonal complement to that test function there is a uniform positive bound. Otherwise take normalized functions of form value at most $o(1)$ along $\eta\to0$. Uniform ellipticity and bounded potential give an $H^1$ bound. A subsequence converges locally in $L^2$ after centering. The limit is orthogonal to both whole-line modes. Outside a sufficiently large fixed central interval the potential is uniformly positive by exponential localization and the gap at $M$. Taking lower limits first on a large interval then increasing the interval therefore bounds the limiting form below by the whole-line form of the limit plus a positive constant times any lost mass. This contradicts the positive whole-line gap on the indicated complement. The min-max principle now gives the required bound on the compressed operator. The inverse maps $L^2$ to $H^2$ uniformly, since the coefficient $f^2$ is bounded away from zero, its first derivative is bounded, and the projection term is controlled by testing against the smooth $\phi_y$.

Correct $P_y$ by $u_y\perp\phi_y$ to annul the projected gradient. The inverse estimate and Taylor expansion give $\|u_y\|_{H^2}=O(\eta^{3/4})$. Explicitly, apply the inverse with a minus sign to the projected residual plus nonlinear remainder. On a ball of radius $C\eta^{3/4}$ the remainder is quadratically small and has Lipschitz constant $O(\eta^{3/4})$ by the uniform one-dimensional Sobolev bound. This gives a contraction. The projection and its first two derivatives are uniformly bounded because $\|\phi_y\|^2\to E$. Differentiating the fixed point equation preserves the estimate, using the projection to identify nearby complement spaces. At $M$ the same construction needs no projection. Reflection at $y=0$ removes the remaining odd component of the droplet residual.

These corrections change the energies by $O(\eta^{3/2})$ including two displacement derivatives, by multiplying the residual by the correction and bounding the quadratic remainder. In the uncorrected difference expand the integrands at $\eta=0$. Terms from differentiating $M$ cancel after integration by parts by stationarity of both homogeneous profiles. The remaining derivative is the integral in (3) with weight $(x+y)^2$, hence $I_2+y^2 I_0$. The Taylor remainder is $O(\eta^2)$ since every difference contains an exponentially localized factor and the extra powers of $x$ are integrable against it. This gives (4) and the second derivative $2\eta I_0+O(\eta^{3/2})$ of the reduced energy.

At $y=0$ the tangent $\partial_y(P_y+u_y)$ has squared norm $E+O(\eta^{3/4})$ and lies within $O(\eta^{3/4})$ in $H^2$ of the cut-off translation mode. Applying the corrected Hessian to this tangent gives $O(\eta^{3/4})$ in $L^2$. The compression to its orthogonal complement retains the gap and single negative direction by the same argument above. In the decomposition into normalized tangent and complement, the Schur correction to the small eigenvalue is therefore $O(\eta^{3/2})$. This proves (5).

## 4. What limits the Rabi-only scaling?

Take the derivative at $\eta=0$ first. For fixed $r\in(0,1)$ as $h\downarrow0$, put $Y=a\sqrt{2h/(3s)}$. Then
$$
 \begin{aligned}
 \mathcal{B}(0)&=\frac{4}{15}6^{5/4}r^{1/6}
 \left[1+\frac{5(1-2s^2)}{42s a^2}Y+O(h)\right],\\
 \partial_\eta\log\mathcal{B}(0)&=\frac{I_2}{E}
 =-\frac{5\pi^2 a^2 s(s+\chi)}{2\lambda^3}+O(\lambda^{-2}),\\
 \partial_\eta\lambda_{\rm tr}(0)&=\frac{2I_0}{E}
 =-\frac{15 a^2 s(s+\chi)}{\lambda^2}+O(\lambda^{-1}),
 \qquad \lambda\sim a\sqrt{6sh}.
 \end{aligned}                                                    \tag{6}
$$
Thus for nominal sodium coupling $\chi=-1$ the barrier increases under weak axial curvature sufficiently close to the spinodal. Its **relative** response grows as $h^{-3/2}$. A small droplet relative to $R_x$ alone is a poor test of the homogeneous approximation. The linear error diagnostic involves $\eta h^{-3/2}$ even though the squared size ratio scales as $\eta h^{-1/2}$. In addition to the thermal window in the question, use of the leading Rabi law at first order calls for both the displayed homogeneous correction and $|\eta I_2/E|$ to be small. Equation (6) is a sequential limit. It does not establish a uniform error estimate across the crossover or extend thermal activation to zero barrier.

For the first line, write $B=b z_m$, $C=p-z_m^2$, $t_*=\lambda/(B+c)$. Changing variables in the first integral gives
$$
 E=8\int_0^{t_*}\frac{t\sqrt{\lambda-2Bt+Ct^2}}{(1+t^2)^2}\,dt
 =\frac{8\lambda^{5/2}}{15 B^2}
 \left[1+\frac{3 C}{7 B^2}\lambda+O(\lambda^2)\right].
$$
Indeed with $v=t/t_*$ the radicand factors as $\lambda(1-v)(1-Ct_*^2v/\lambda)$ and $t_*=\lambda(1+C\lambda/(4B^2)+O(\lambda^2))/(2B)$. The two integrals of $v\sqrt{1-v}$ and $v^2\sqrt{1-v}$ are $4/15$ and $16/105$. Taylor expansion of $d=r z_m/\sqrt{1-z_m^2}-z_m$ gives
$$
 z_m=s+Y-\frac{1+4s^2}{6s a^2}Y^2+O(Y^3),\qquad
 \lambda=3sY+\frac{1-2s^2}{a^2}Y^2+O(Y^3).
$$
Using $B^2=a^2s^2+2s(1-2s^2)Y+O(Y^2)$ yields the coefficient in (6).

For the moments, set $u=kx$. Equation (2) gives
$$
 z_m-z_b=\frac{\lambda}{s}\operatorname{sech}^2(u/2)+O(\lambda^2 e^{-|u|}),
 \qquad W=O(\lambda^3 e^{-2|u|}).
$$
The errors follow by expanding the positive denominator after factoring out $1+\cosh u$. The integrals of $\operatorname{sech}^2(u/2)$ against $1,u^2$ on the line are $4,4\pi^2/3$. For the second use the expansion $4\sum_{j\ge1}(-1)^{j-1}j e^{-ju}$ for $u>0$, integrable termwise with that weight. Inserting $G(z_b)-G(z_m)=-(z_m+\chi)(z_m-z_b)+(z_m-z_b)^2/2$ proves the remaining lines.

## 5. Finite detuning and a sign reversal

Here are enclosures for **all** $-\chi\in[0.998,1.002]$. The rows satisfy $\chi\le-s$. The middle row is motivated by the example of a drive near 300 Hz at a central interaction scale near 1 kHz and distance near 60 Hz in the [temperature study](https://arxiv.org/pdf/2504.03528). The values here are exact parameter choices, independent of experimental uncertainties.

| $r$ | $h$ | $\mathcal B(0)$ | $I_0/E$ | $I_2/E$ |
|---:|---:|---:|---:|---:|
| 0.10 | 0.06 | [1.6800, 1.6937] | [1.3360, 1.4771] | [−6.4985, −5.3994] |
| 0.30 | 0.06 | [2.0767, 2.0938] | [4.5460, 4.7343] | [15.1351, 16.2556] |
| 0.30 | 0.15 | [2.1611, 2.1800] | [1.5043, 1.6099] | [−4.2307, −3.8681] |

These signs distinguish the finite spatial width of a droplet from its preferred position. For instance, a rate integral assigning the homogeneous central barrier to a droplet placed exactly at the center misses a *decrease* in the first row but an *increase* in the second. Comparing two trap radii at the same central parameters and measuring an Arrhenius slope for **first** central bubbles would test that effect, subject to controlling prefactors and the spatial selection of events. If an effective Boltzmann weight for the displacement is used with a locally constant measure, its local Gaussian variance in dimensionless position is $k_BT/(2 E_* \eta I_0)$ at leading order. This is only the quadratic approximation to one coordinate.

To reproduce the table run **python -B -I -X utf8 check.py** in this directory with Python 3. The program uses only the standard library. It encloses integrands on intervals of width $1/512$ on $0\le u\le28$ by outward integer arithmetic in units of $10^{-30}$. It brackets $a$ by cubing and $b$ by monotonicity, then encloses the step multiplier $\exp(-1/512)$ by successive Taylor sums. With $e=\exp(-u)$ it uses
$$
 D=2 b z_m e+c(1+e^2),\quad t=2\lambda e/D,\quad
 w=z_m-z_b=\frac{2t(b+z_m t)}{1+t^2},\qquad
 W=\left(\frac{2 k t c (1-e^2)}{D(1+t^2)}\right)^2 .
$$
For $u\ge28$ the program verifies $c>1/5$ and $e<1/100$. Thus $t\le10e$, $w\le22e$, $W\le400e^2$. Both $W$ and the absolute bracket in (3) are bounded by $64e$, using $|z_m+\chi|\le1.002$. Integrating this majorant with weights $1,u^2$ bounds the omitted tails. The printed intervals are scaled by $10^4$.

**Scope.** This treats the central index-one saddle of (1) in the table. It excludes the dilute edge and imposes local equilibrium values at the ends. It leaves open the competition with other escape paths, the determinant of all the coupled fields and the conversion from nucleation to measured spatially averaged decay. In particular, the [relative-phase simulations of Sivasankar et al.](https://arxiv.org/pdf/2602.03834) caution against treating the phase-locked static description as a dynamical theory. The interval calculation checks the integrals in this model. The problem has no official checking program.
