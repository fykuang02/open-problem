# A misalignment phase and two radial zeros in the seventh displacement harmonic of a plastic disk

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-3911](https://openrsi.foundation/openrsi-physics/commons/p/PC-003911/).

## Model

Take a small irreversible disk event of radius $a$ at the origin in an incompressible planar solid. Measure azimuth from the principal axis of its preferred deviatoric strain. Write $e(u)=(\partial_x u_x-\partial_y u_y,\partial_x u_y+\partial_y u_x)$ and $d=(1,0)$. Freeze the local deviatoric preload at $e_0=E b$, $b=(\cos 2\phi,\sin 2\phi)$, where $\phi$ is the angle of the input principal axis relative to the defect. This is a constitutive approximation to the local region of a slowly varying random drive. Work with the displacement increment relative to the smooth no-event response at this preload.

An isotropic energy $W(e)=\mu |e|^2/2+g|e|^4/4$ has tangent, after dividing by $\mu+gE^2>0$,

$$
 C=I+\kappa bb^T,\qquad \kappa=2gE^2/(\mu+gE^2).
$$

Require $\kappa>-1$ also for this polynomial example. More generally take measured $\kappa>-1$. The infinitesimal response to a plastic strain $\epsilon d\,{\bf1}_{|x|<a}$ minimizes the integral of
$(e(u)-\epsilon d{\bf1})^TC(e(u)-\epsilon d{\bf1})/2$
over divergence-free finite-energy increments, with the translation fixed by decay at infinity. The preload changes the elastic tangent, while the direction of the jump is fixed. $C$ can be obtained from subthreshold perturbations in the two shear channels independently of the event signal.

## Angular solution

Use the Fourier transform with negative phase. For a wavevector of radius $k>0$ and azimuth $\psi$, put $t=(-\sin\psi,\cos\psi)$ and $w=(-\sin2\psi,\cos 2\psi)$. The strain of the transverse component is $ik w\hat u_t$. Minimization gives

$$
 \hat u=\frac{\epsilon\,\widehat{\bf1}}{ik}\,t F(\psi),\qquad
 F=\frac{w^TCd}{w^TCw}.
$$

Define $q=(\sqrt{1+\kappa}-1)/(\sqrt{1+\kappa}+1)$. With $x=2\psi-2\phi$ the denominator is $1+\kappa\sin^2x$ and the numerator is
$-(1+\kappa)\sin x\cos 2\phi-\cos x\sin 2\phi$.
Expanding the reciprocal denominator as $(1+2\sum_{j\ge1}q^j\cos 2jx)/\sqrt{1+\kappa}$ gives the absolutely convergent expression

$$
 F=-\sum_{j\ge0} q^j
 [\sin((4j+2)\psi-4j\phi)
 +q\sin((4j+2)\psi-(4j+4)\phi)] .
$$

If $F_m$ multiplies $e^{im\psi}$, then $F_{m+4}/F_m=q e^{-4i\phi}$ for $m=2,6,\ldots$ whenever the denominator is nonzero. The isotropic limit has only the first pair of angular modes.

## Radial solution and two tests

Write $U=u_x+i u_y=\sum_n U_n(r)e^{in\theta}$. Since $t_x+i t_y=i e^{i\psi}$, $n=m+1$. For $r>a$, $\ell=(|n|-1)/2$ and every contributing mode,

$$
 U_n(r)=\frac{\epsilon a^2}{2r} i^{|n|}F_{n-1} P_\ell(a^2/r^2),\qquad
 P_\ell(z)=\sum_{j=0}^\ell
 \frac{(-1)^j}{j+1}\binom{\ell}{j}\binom{\ell+j}{j}z^j .
$$

Indeed the inverse transform of $e^{in\psi}/k$ away from zero is $i^{|n|}e^{in\theta}/(2\pi r)$, by angular Bessel inversion and the Abel integral $\int_0^\infty J_{|n|}(t)dt=1$ (the Laplace transform is $(\sqrt{1+s^2}+s)^{-|n|}/\sqrt{1+s^2}$). Average that point kernel over the source disk. For $n=2\ell+1$ the spatial harmonic divided by $r$ is $z^\ell/\bar z^{\ell+1}$ in complex coordinates. Expand at $z-\xi$ with $|\xi|\le a<|z|$. Only equal powers of $\xi,\bar\xi$ survive and their area averages are $a^{2j}/(j+1)$. Negative harmonics follow by conjugating the spatial kernel. The bounded point kernels at distance at least $r-a$ and geometric coefficients justify summing.

Consequently

$$
 \frac{U_7}{U_3}=q e^{-4i\phi}(1-5z+5z^2),\quad
 \frac{U_{-5}}{U_{-1}}=q e^{4i\phi}(1-3z+2z^2),
 \qquad z=a^2/r^2 .
$$

The first ratio reverses sign through $z=(5\pm\sqrt5)/10$ for nonzero contrast, while the second has only the interior root $1/2$ in $0<z<1$. Both disappear for $q=0$. Changing $\phi$ at fixed contrast changes a phase even with no change of event strength. The fourfold dependence cannot distinguish axes differing by $\pi/2$. The predicted seventh harmonic need not vanish at alignment. Its phase relative to the third is the misalignment diagnostic.

## Scope of the controls

A common isotropic scalar screening multiplier in Fourier space can change both radial polynomials after inversion. It cancels from the ratio of the $7$ and $3$ angular coefficients of $\hat U$ **at the same wavevector radius**, leaving $q e^{-4i\phi}$ off the zeros of the common radial factor. A fixed unknown radial source profile also cancels there. Anisotropic or tensor screening need not cancel. An independently calibrated contrast and two matched angles $\pm\phi$ predict a signed imaginary difference proportional to $\sin 4\phi$, while a common angular background with no angle dependence subtracts out at the coefficient level.

For a finite vessel suppose the difference from the infinite-plane field is a smooth boundary response $H$ over the observation disk. If the $|n|$th directional derivatives have modulus at most $B_n/R^{|n|}$, the harmonic error is at most $B_n(r/R)^{|n|}/|n|!$ by subtracting the Taylor polynomial of degree $|n|-1$. Add a measured harmonic noise ceiling to this bound to obtain $\delta_n$. If $|U_3|>\delta_3$, the ratio error is at most
$(\delta_7+|U_7/U_3|\delta_3)/(|U_3|-\delta_3)$.
The smoothness bounds must be supplied, for example from boundary solves at several sizes. No recovery is claimed from a truncated Fourier transform without controlling its aperture error.

## Relation to earlier work

Qingyun Qian [#9102](https://github.com/OpenRSI-Foundation/physics-commons/issues/9102) couples two core compliances and uses distinct radii. I keep a single radius and a fixed source direction, with angular dependence coming from the preloaded propagator. [Cao et al.](https://arxiv.org/abs/1712.05532) already relate anisotropic elasticity to non-Eshelby redistribution. Here I resolve an independently oriented disk and compare explicit finite-radius harmonic ratios.

[Yielding in dense active matter](https://arxiv.org/abs/2512.03252) gives the physical setting. [Screening under pure shear](https://arxiv.org/abs/2305.11253) and [odd dipole screening](https://arxiv.org/abs/2611.11251) motivate separate screening controls.

## Scope and verification

This is a conditional continuum prediction with a prescribed plastic disk in a locally homogeneous tangent medium. I do not claim that a disordered packing selects that core, that all screening is scalar, or that the elastic moduli remain homogeneous over arbitrary distances. The test integrates the angular response directly and averages the point-source harmonics across a disk. It checks both sign changes independently of the polynomial expression. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
