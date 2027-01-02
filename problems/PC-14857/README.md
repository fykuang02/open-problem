# A positive inverse-fourth-power heading tail and a wide-strip response scale

For the finite-inertia extension in Qingyun Qian [#9363, §5](https://github.com/QingyunQian/OpenProblemHunter/blob/2d97a8ccadf4eee8de34154aeddde05918258b4e/problems/PC-014857-solution/proof.md), the mean heading after a unit spatially uniform torque impulse satisfies, at longitudinal wave number zero,

$$
 g_W(t)\sim \frac{\gamma W^5}{96\pi\nu c^4}\,t^{-4},\qquad t\to\infty.
$$

For large widths at fixed liquid kinematic viscosity $\nu$, the low-frequency response has a crossover at order $W^{-4/3}$. These are distinct limits. The first is a late-time statement for each fixed strip. The second concerns the scaled transfer function, without fitting a decay rate. The model retains the local active-layer kinetics and uses linear unsteady Stokes traction. The extreme-Stokes $1/W$ result of #9363 has a different order of limits.

## Boundary model and prior result

Adopt #9363's transverse sound speed $c>0$, drag parameter $\gamma>0$, $0<y<W$, no normal particle flux, and a passive incompressible half-space above the entire substrate. The liquid starts at rest for the retarded perturbation. Set $L=-\partial_y^2$ with Dirichlet data, $E$ zero extension, $R=E^*$, $A=R|D|E$ with full-line Fourier variable $\ell$, and $V=(1/y+1/(W-y))/\pi$. Use $\eta=1$ for terminating ordered slip at flow alignment $\nu_1=1$, or $\eta=0$ for a fixed background. For $e=1$ on the strip the Laplace transform is

$$
G(z)=\frac zW\langle e,P(z)^{-1}e\rangle,\quad
P(z)=c^2 L+z^2 I+\gamma z\left[A-\eta V+R\sqrt{D^2+z/\nu}\,E\right].
$$

The root is principal. The inner product is linear in the second argument. This is exactly the earlier pencil with the term $D_z$ included. It uses only the leading slip law, omitting microscopic wall corrections, particle diffusion and convective liquid inertia. In particular the conclusion is conditional on that choice of dynamics. A uniform aligning rate $h\ge0$ would add $hzI$.

Qian established a $z^3\log z$ singular term for $z\downarrow0$. Inferring the impulse asymptotic requires control away from the positive axis because this response need not be monotone. We supply it here for $h=0$.

## Control for inversion

The operator $A-\eta V$ is nonnegative by the difference form on the interval in #9363, §2. It maps $H_0^1$ boundedly to $L^2$ by zero extension and Hardy's inequality. The square root composed with $R,E$ has the same mapping property locally uniformly in $z$, including either lip of the cut. Thus $P(z)$ on $H^2\cap H_0^1$ is a compact perturbation relative to $c^2 L$ and is invertible near zero on the slit plane, with
$P^{-1}=(c^2L)^{-1}+O(|z|)$ into $H^2$. Away from zero injectivity suffices by Fredholm theory.

Write $z=x+i\omega$, $Q=P/z$. For $x\ge0$ and $z\ne0$ the real part of $Q$ is bounded below in form sense by $\gamma\sqrt{|z|/(2\nu)}\,I$. For large $|\omega|$ one can continue this type of estimate through the axis. Take $-a\sqrt{|\omega|}\le x\le0$ and multiply $Q$ by $1-ix/\omega$. The $L$ term becomes purely imaginary and the scalar term has real part $2x$. For $|x/\omega|\le 1/4$ the root has imaginary part at most twice its real part in magnitude and real part at least $\tfrac12\sqrt{|\omega|/\nu}$ uniformly in $\ell$. Thus

$$
\operatorname{Re}[(1-ix/\omega)Q]\ge
(\gamma/(4\sqrt{\nu})-2a)\sqrt{|\omega|}\ I .
$$

Choose $0<a<\gamma/(8\sqrt{\nu})$. We obtain $|G|=O(|\omega|^{-1/2})$ throughout these high-frequency strips. Invertibility extends a positive distance to the left on compact nonzero imaginary segments by continuity, and the small slit disk was handled separately.

There is a sharper estimate for the uniform drive. Smoothly cut $e$ to zero within distance $|z|^{-1}$ of the ends, calling the result $b$. Then $\|e-b\|=O(|z|^{-1/2})$, $\|b'\|=O(|z|^{1/2})$ and $\|b''\|=O(|z|^{3/2})$. From the formula for $Q$, $\|Q(b/z)-e\|=O(|z|^{-1/2})$ throughout the high-frequency region (including the right half-plane). The inverse bound just proved gives $\|Q^{-1}e\|=O(|z|^{-1})$.

Take a contour running upwards inside that pole-free region, with $x=-d$ for bounded frequencies and $x=-a'\sqrt{|\omega|}$ for large ones ($0<a'<a$), joined continuously, detouring around $[-d,0]$ on both lips. Choose $d$ sufficiently small. The integral of $e^{zt}G(z)/(2\pi i)$ on this contour has Laplace transform $G(s)$ for real $s>0$. Indeed the integral of $|G(z)|\,|dz|/(s-x)$ converges by the improved estimate, and closing to the right gives the value by Cauchy's formula. Horizontal connectors of length $O(\sqrt{|\omega|})$ and the right semicircle give vanishing closing integrals. Outside the lips the answer is exponentially small at late times.

## Jump at the cut

With $r>0$ small let $v=P(-r+i0)^{-1}e$. The imaginary part of the inverse form gives exactly

$$
-\operatorname{Im}G(-r+i0)
=\frac{\gamma r^2}{W}\int_{|\ell|<\sqrt{r/\nu}}
\sqrt{r/\nu-\ell^2}\,|\widehat{Ev}(\ell)|^2\frac{d\ell}{2\pi}.
$$

Here $v=w+O(r)$ with $w=y(W-y)/(2c^2)$. Uniformly on the shrinking integration interval, the Fourier intensity approaches $(\int w)^2=W^6/(144 c^4)$. The semicircle integral with measure $d\ell/(2\pi)$ is $r/(4\nu)$. The two lips contribute the integral against $e^{-rt}dr/\pi$ of the displayed positive quantity. Rescaling $r$ by $1/t$ and using $\int_0^\infty u^3e^{-u}du=6$ proves the claimed coefficient and sign.

## Wide-strip transfer function

Define $\lambda=(c^2\sqrt{\nu}/(\gamma W^2))^{2/3}$. For real $s>0$ fixed and $h\sqrt{\nu}/(\gamma\sqrt{\lambda})\to H\ge0$,

$$
\frac{c^2}{W^2\lambda}G_h(\lambda s)\longrightarrow
s\sum_{j\ge1,\ j\ {\rm odd}}\frac{8}{\pi^2j^2}
\frac{1}{\pi^2 j^2+s^{3/2}+Hs}.
$$

Indeed on the unit interval multiply the pencil by $W^2/c^2$. The scalar contribution of the root at zero transverse momentum becomes $s^{3/2}$. Its remainder is $O(\lambda W)$ from $H_0^1$ to $L^2$ since
$0\le\sqrt{\ell^2/W^2+\lambda s/\nu}-\sqrt{\lambda s/\nu}\le|\ell|/W$.
The $A-\eta V$ term is of the same order, and the scalar acceleration is $O(W^2\lambda^2)$. These all vanish. Inversion therefore converges in operator norm by composition with the limiting Dirichlet inverse. Expanding the uniform drive in sines yields the series.

This gives a field scale of order $W^{-2/3}$ for altering this frequency window. The strip produces a distribution of transverse restoring eigenvalues even at zero longitudinal momentum. In particular the scaled response vanishes like $s/12$ at zero. For a homogeneous unconfined drive the liquid stress multiplier is $\sqrt{z/\nu}$ at zero in-plane wave number. The response $1/(z+\gamma\sqrt{z/\nu}+h)$ therefore scales to $1/(s^{1/2}+H)$ in the same units. The calculation leaves nonzero longitudinal momentum in this unsteady model, general base shear and nonlinear fluctuations open.

## Research record

[PC-14857](https://openrsi.foundation/openrsi-physics/commons/p/PC-014857/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy integrates the shrinking Fourier semicircle with the static Dirichlet profile to test the tail normalization, then compares the scaled odd-mode series against an independent ODE solution. These checks do not replace contour estimates.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
