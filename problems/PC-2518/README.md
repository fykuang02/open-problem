# Which disclination profiles produce a rotation-dominated annulus?

This is a conditional prediction for the active Stokes part of a bulk flow near a locally straight disclination. I compute the azimuthal average of the second invariant of the velocity gradient, the sign change with profile and the corresponding spectrum **per unit length**. The result distinguishes the annulus outside a core from the defect center. A zero invariant on the line can coexist with either sign nearby.

The starting point is the local half-turn description of [Binysh et al.](https://arxiv.org/pdf/1909.07109). See also [the viscometric constraint study](https://www.nature.com/articles/s41567-023-02336-5), the [2025 APS abstract on three-dimensional flow structures](https://meetings-archive.aps.org/smt/2025/mar-j63/8/) and [the bulk spectral analysis, especially Fig. 2](https://arxiv.org/pdf/1912.09680). That spectrum includes a $k^{-5}$ guide. Here I calculate the coefficient for a specified local stress model and separate its profile dependence from the profile dependence of the invariant.

## Geometry and result

Let the tangent be $e_z$, let $a=e_x$, $b=c e_y+s e_z$ with $s=\sqrt{1-c^2}$, and take
$$
 n=a\cos((\theta-\delta)/2)+b\sin((\theta-\delta)/2).
$$
The rotation axis has tangent projection $c$. The two wedges have $c=\pm1$ and pure twist has $c=0$. Use the first angular harmonic of alignment,
$$
 Q_1=\tfrac q2 S(r)\left[(aa^T-bb^T)\cos(\theta-\delta)
       +(ab^T+ba^T)\sin(\theta-\delta)\right].
$$
The mean term of $q(nn^T-I/3)$ is spatially constant for the exact straight texture. I filter only the winding part by a radial envelope $S$, normalized near the line and decaying on a length $R$. Solve the translation-invariant Stokes problem $\eta\Delta u-\nabla p=\alpha\nabla\cdot Q_1$, $\nabla\cdot u=0$ in the transverse plane, retaining all three velocity components. Set
$$
 L=\alpha q/(2\eta),\qquad A=(1+c)^2/4,\qquad B=(1-c)^2/4.
$$
For $S=e^{-r/R}$ or a smooth cutoff constant one at small radii, with compact support, the angular average obeys
$$
 \left\langle -\tfrac12\operatorname{tr}[(\nabla u)^2]\right\rangle_\theta
 \ \longrightarrow\ L^2\left(\frac{A^2}{18}-\frac{23B^2}{450}\right)
 \quad (r/R\to0). \tag{1}
$$
The left side is half the difference of squared Frobenius norms of rotation and strain tensors. Thus the isolated contribution is positive precisely for
$$
 c>\frac{(23/25)^{1/4}-1}{(23/25)^{1/4}+1}
 \simeq-0.01042.
$$
In particular the twist value is $L^2/3600$, two hundred times smaller than the positive wedge value. The result describes the ideal zero-core limit. A smooth core can be treated by taking its radius to zero at fixed $r$ before this limit.

## Projected force and rotation

Write $e=(\cos\varphi,\sin\varphi,0)$, $t=(-\sin\varphi,\cos\varphi,0)$ for the wavevector direction and its perpendicular. Let $M(\varphi)$ be the bracket in $Q_1$ with $\theta=\varphi$. Direct multiplication gives
$$
 T=t^TM e=-A\sin(\varphi+\delta)-B\sin(3\varphi-\delta),\quad
 Z=e_z^TM e=\tfrac s2[(1-c)\sin(2\varphi-\delta)-(1+c)\sin\delta].
$$
In the transform convention $\widehat f=\int e^{-ik e\cdot x}f(x)\,d^2x$ define $H(k)=\int_0^\infty S(r)J_1(kr)r\,dr$. The alignment transform is $-2\pi i(q/2)H M$. Removing longitudinal pressure gives
$$
 \widehat u=-2\pi L(H/k)(T t+Z e_z).
$$
The axial velocity contributes equally to strain and rotation because the $z$ derivative is zero. Thus it drops out of (1).

For axial vorticity the inverse angular harmonics of orders one and three have opposite signs, from $i^m$. Inverting the order-one Hankel transform and using $J_3(x)=4J_2(x)/x-J_1(x)$ gives
$$
 \omega_z/L=-A S(r)\sin(\theta+\delta)
   +B\left(\frac4{r^3}\int_0^r t^2 S(t)\,dt-S(r)\right)\sin(3\theta-\delta).
$$
Indeed $\int_0^r t^2 J_1(kt)\,dt=r^2J_2(kr)/k$. These identities also follow by smooth cutoff and Hankel inversion in $L^2(r\,dr)$ followed by integration. The two radial coefficients tend to $-A$ and $B/3$.

Use the stream function $u_\perp=(-\psi_y,\psi_x)$ so $\Delta\psi=\omega_z$. Up to a linear function the leading stream terms are $L r^2 f(\theta)$, with
$$
 f=-\frac A3\sin(\theta+\delta)-\frac B{15}\sin(3\theta-\delta).
$$
For each harmonic $m$ this follows by dividing its vorticity amplitude by $4-m^2$. The $O(r/R)$ vorticity remainders have stream Hessian $O((r/R)(1+|\log(r/R)|))$: integrate the convergent local power series termwise using $\Delta (r^\nu e^{im\theta})=(\nu^2-m^2)r^{\nu-2}e^{im\theta}$ and a logarithm at $\nu=m=3$. Only regular homogeneous modes are allowed by the finite velocity energy and absence of axis sources, and the regular $m=3$ term also has vanishing Hessian there. For a bounded smoothing of $S$ differing only inside radius $a_0$, the stress changes by $O(a_0)$ in transverse $L^2$ and the Stokes gradient multiplier is bounded on $L^2$. At fixed exterior radius the velocity-gradient change even tends to zero pointwise, by the off-origin $O(|x|^{-2})$ kernel for the order-zero Stokes multiplier (second derivatives of the planar log kernel and fourth derivatives of $|x|^2\log|x|$).

The invariant equals the determinant of the stream Hessian. In the orthonormal polar frame the Hessian for $r^2 f$ has entries $2f,f',2f+f''$. Angular averaging its determinant gives $4\langle f^2\rangle-3\langle(f')^2\rangle$. Orthogonality proves (1). This is a signed mean and does not specify the fraction of angular positions of each sign. The full local gradient of the isolated velocity is odd under transverse inversion, so a constant ambient gradient has zero averaged cross term. Its own invariant must still be subtracted. A smooth ambient gradient varying by $O(r)$ produces an additional vanishing cross term since the axial velocity gradient is bounded (its forcing has modes zero and two proportional to $O(1/r)$, neither resonant with radial degree one).

## A length-dependent spectral test

The energy per length $\tfrac12\int |u|^2 d^2x$ has one-dimensional spectrum
$$
 E(k)=\pi L^2 C(c,\delta)\frac{|H(k)|^2}{k},\quad
 C=\frac{A^2+B^2}{2}+\frac{s^2}{4}
 \left[\frac{(1-c)^2}{2}+(1+c)^2\sin^2\delta\right].
$$
This follows from Parseval and $\langle T^2+Z^2\rangle_\varphi$. For the exponential envelope differentiating the Laplace transform of $J_0$ gives $H=k/(k^2+R^{-2})^{3/2}$. Hence the peak is at $1/(\sqrt5 R)$ and the large-$k$ coefficient of $k^{-5}$ is $\pi L^2 C$. The opposite wedges have identical spectral coefficients but opposite invariant signs. Twist varies with phase even though its mean invariant is phase independent. The peak and power range pertain to the stated envelope before a finite core is resolved.

For example, in an incoherent straight-segment approximation, bin line length per unit volume into a measure $d\Lambda_j(c,\delta,R)$ for each loop-size class or wrapping sector $j$. Treat end effects as negligible and assume cross spectra vanish after averaging. Then its spectrum divided by $\pi L^2 k$ is
$$
 \int \frac{C(c,\delta)}{(k^2+R^{-2})^3}\,d\Lambda_j .
$$
The corresponding rotation prediction averages (1) against the normalized measure. These are distinct conditional statistics. A class with larger $R$ can shift its peak without changing its near-core sign. In transverse real space, multiplying (1) by $L^{-2}$ gives the inner limit of a profile depending only on $r/R,c,\delta$ by rescaling Stokes. Its signed plane integral vanishes by incompressibility and Parseval. Thus nonzero inner biases must be compensated elsewhere. Neither $R$ nor the distribution of profiles follows from this construction. Testing the two relations jointly needs curvature, screening, passive stresses and the interference of neighboring lines assessed independently. No measured bulk conditional statistics are claimed.

## Research record

[PC-2518](https://openrsi.foundation/openrsi-physics/commons/p/PC-002518/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Directly constructs the director tensors and tests their projected spectral weights, the stream-Hessian averages and the spectral maximum.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
