# Charge and orientation weights in the flow spectrum of mixed defects

[Amiri, Mueller and Doostmohammadi](https://arxiv.org/pdf/2106.03144) report a change in the kinetic spectrum and vorticity correlation as the polar and apolar elasticities vary (Figs. 3–4). The mean absolute charge used to characterize the crossover misses two effects. In the low-inertia regime the solenoidal stress projection distinguishes a spiral from a radial $+1$ defect, and the pair term between a $+1$ defect and a half defect can even change sign at unchanged counts, positions and single-defect spectral weights.

I derive an orientation-resolved pair kernel, a conditional small-scale law for a stationary ensemble, and a direct elastic-stress control. These are partial results for [PC-7420](https://openrsi.foundation/openrsi-physics/commons/p/PC-007420/). The spectral power by itself has precedents in vortex and phase-ordering arguments. The aim here is the projected coefficient and the interference, including the particular marks needed to measure them.

## Flow projection and conventions

Use the incompressible, constant-viscosity, zero-inertia form of Eq. (1) of Amiri et al.,
$$
(\xi-\eta\Delta)u=-\nabla p-\zeta\nabla\cdot Q+f_{\rm other},\qquad
Q=\begin{pmatrix}q_1&q_2\\q_2&-q_1\end{pmatrix},\qquad q=q_1+iq_2.
$$
Here $\eta>0$ and $\xi\ge0$. In their polar realization $q=(p_x+i p_y)^2/2$ for the polarity vector. Elastic stress divergence, direct polar forcing and any other known forces enter $f_{\rm other}$. Keep them as separate channels below. Assume spatial and temporal stationarity, with mean flow and mean vorticity subtracted. Only equal-time spatial homogeneity is needed for the formulas.

Use Fourier transform $\int e^{-ik\cdot x}\cdot\,d^2x$, write $k$ also for the magnitude, and put $n=(\cos\varphi,\sin\varphi)$, $t=(-\sin\varphi,\cos\varphi)$. The active stress alone generates
$$
\widehat\omega_A=H(k)t^T\widehat Q n,\qquad
H(k)=\zeta k^2/(\xi+\eta k^2),\quad
t^T\widehat Q n=\widehat q_2\cos2\varphi-\widehat q_1\sin2\varphi
$$
for $\omega=\partial_x u_y-\partial_y u_x$. This uses the transverse component of the divergence, so pure pressure forcing drops out. Let $S(k)$ denote angularly averaged vorticity power per unit area, using the transform convention above. Then
$$
E(k)=S(k)/(4\pi k),\qquad
C_\omega(r)=\int_0^\infty J_0(kr) S(k)\,k\,dk/(2\pi).
$$
Thus $\int E\,dk=\langle |u|^2\rangle/2$ and $C_\omega$ is the angularly averaged unnormalized covariance. A normalized curve requires division by the actual $C_\omega(0)$. Use finite boxes or an infrared cutoff if needed, for example for unscreened velocity variance. The short-scale conclusions need only finite low-frequency vorticity variance.

## An exact defect-channel formula

Construct a reference tensor from measured centers $X_j$, charges $s_j\in\{1/2,-1/2,1,-1\}$, amplitudes $b_j\ge0$ and tensor phases $\alpha_j$. Write $m_j=2s_j$, $p_j=|m_j|$ and $\ell_j=m_j-2$. Use the complex representation
$$
q_D(x)=\sum_j b_j e^{-|x-X_j|/L}
 \exp[i(m_j\arg(x-X_j)+\alpha_j)] .
$$
$L>0$ is a fixed patch length. One can mollify the tensor by a normalized radial Gaussian of width $a$ to specify a finite core. In this case multiply all patch transforms below by $e^{-a^2 k^2/2}$. The remainder is the **actual** $q-q_D$, using the same smoothing convention. The decomposition never assumes the sum by itself solves an order-parameter equation. A sign reversal of the polar vector across a cut leaves $q$ unchanged. A string with varying magnitude can contribute appreciably to the remainder.

Let $h=1/L$, $B=\sqrt{k^2+h^2}$. The active vorticity mode from the reference tensor at zero core size is
$$
H(k)\sum_j e^{-ik n\cdot X_j} (-i)^{p_j} b_j A_{p_j}(k)
\sin(\ell_j\varphi+\alpha_j),\qquad
A_p(k)=2\pi\left(\frac{k}{B+h}\right)^p
\left(\frac{p}{B^2}+\frac{h}{B^3}\right).
\tag{1}
$$
To see this, the angular integral of each harmonic gives $2\pi(-i)^{|m|}J_{|m|}(kr)e^{im\varphi}$, using the same phase for positive and negative harmonics of equal order. Apply this separately to the cosine and sine in the real tensor components. The radial integral with measure $r\,dr$ follows by differentiating
$\int_0^\infty e^{-hr}J_p(kr)\,dr=(k/(B+h))^p/B$ with respect to $-h$. This last identity also follows by Fourier expansion of $(h+ik\cos\theta)^{-1}$: its coefficients of orders $\pm p$ are $(-ik/(B+h))^p/B$ by the geometric series.

For two marks $i,j$ let $X_i-X_j=\rho(\cos\psi,\sin\psi)$. Define
$$
F(l,\alpha)=(-i)^{|l|}J_{|l|}(k\rho)\cos(l\psi+\alpha),\qquad
K_{ij}=\tfrac12\mathrm{Re}\left[(-i)^{p_i}i^{p_j}
\left\{F(\ell_i-\ell_j,\alpha_i-\alpha_j)-
F(\ell_i+\ell_j,\alpha_i+\alpha_j)\right\}\right].
\tag{2}
$$
This is the integrated ordered-pair kernel after angular averaging, by the product-to-sum identity. At coincident positions only order zero survives and the displacement angle is immaterial. For a finite list on the plane the angular power is the sum of
$H^2 b_i b_j A_{p_i} A_{p_j}K_{ij}$ over all ordered pairs. For a stationary ensemble use the diagonal intensity and the connected off-diagonal pair measure per area as described below. At positive $k$ the homogeneous disconnected part contributes only at zero frequency.

In particular the interference of a $+1$ mark $i$ with a $+1/2$ mark $j$ has
$$
 K_{ij}=-J_1(k\rho)\sin\alpha_i\sin(\alpha_j-\psi).
$$
With $-1/2$ in its place the result is $+J_3(k\rho)\sin\alpha_i\sin(\alpha_j-3\psi)$. The two cross terms turn on linearly and cubically in $k\rho$, respectively, after factoring out the radial amplitudes. Orientations matter even at fixed charge.

For a concrete matched comparison form independently oriented groups of four marks with one of each charge. Give the positive pair fixed separation $\rho$, take $\alpha_{+1}=\pi/2$ and choose $\alpha_{+1/2}=\psi\pm\pi/2$. Use independent uniform tensor phases for the negative marks. Add the same random $0$ or $\pi$ with equal probability to all four tensor phases in a group. Use independent choices across groups. This makes every cross-group term average to zero. The construction is isotropic if the group geometry is uniformly rotated and the phases transform by $\alpha\mapsto\alpha+(2-m)\theta$ for rotation $\theta$. All one-mark distributions and location statistics are the same for the two choices. For group density $\nu$, their difference in $S_D$ (plus choice minus minus choice) is exactly
$$
-4\nu H^2 b_{+1} b_{+1/2} A_2 A_1 J_1(k\rho)
$$
at $a=0$, with fixed amplitudes. This example tests the reference channel, without claiming these groups realize a turbulent invariant measure. It isolates an orientational pair statistic without changing the elastic operator.

## The limiting small-scale coefficient

Assume a simple stationary point process with finite intensity measure $\mu$ of marks and bounded amplitudes. Suppose the off-diagonal second factorial measure reduced per unit area, minus the product of one-mark intensities times Lebesgue displacement measure, has finite total variation over displacements and marks. It may contain atoms at nonzero separations. These hypotheses are sufficient and can be relaxed. They do not require independent marks.

For clarity, expanding the variance of a sum of translated patches gives one integral over the intensity for $i=j$ and a second over this signed measure for $i\ne j$. This follows first for compactly supported test functions by the definitions of the two intensity measures and subtraction of the squared mean. The exponential patches are integrable and square integrable. Truncation and the finite variation assumption extend the expansion to them by the convolution bound. Fourier transformation of the two convolutions multiplies the patch transforms and inserts the displacement phase for each distinct pair, giving (1)–(2) after angular averaging.

Since $k^2 A_p\to2\pi p$, $H\to\zeta/\eta$ and the orders in (2) are bounded, every fixed nonzero-separation pair contributes zero to the limit of $k^4 S_D(k)$ by the decay of fixed-order Bessel functions. The kernels are uniformly bounded, so dominated convergence applies. For the diagonal, the angular averages of the squared sine are $1/2$ unless $m=2$. Hence
$$
k^4 S_D(k)\longrightarrow
C_*=\left(\frac{2\pi\zeta}{\eta}\right)^2\int b^2 w(s,\alpha)\,d\mu,\qquad
w=\begin{cases}
1/2 & s=\pm1/2,\\
2 & s=-1,\\
4\sin^2\alpha & s=+1.
\end{cases}
\tag{3}
$$
For $+1$ the radial and tangential textures have $\alpha=0,\pi$ and zero weight, while a $45^\circ$ spiral has weight four. This is consistent with the special flows of full-integer defects studied by [Rønning et al.](https://arxiv.org/pdf/2303.07063). At equal amplitudes a neutral integer pair has combined weight between two and six versus one for a neutral half pair. Consequently a growing *fraction* of integer defects alone cannot determine even the sign of the change in high-frequency power. At fixed number of neutral pairs converted one-for-one and fixed amplitudes, that conversion by itself **increases** the coefficient.

For the reference flow, $k^5E_D(k)\to C_*/(4\pi)$. More robustly, for fixed $b_0>1$,
$$
\lim_{K\to\infty}K^4\int_K^{b_0 K} E_D(k)\,dk=
\frac{C_*}{16\pi}(1-b_0^{-4}),\qquad
\lim_{r\downarrow0}\frac{C_D(0)-C_D(r)}{r^2\log(L/r)}
=\frac{C_*}{8\pi}.
\tag{4}
$$
The second identity follows from $1-J_0(x)=x^2/4+O(x^4)$ up to one. The part above $1/r$ is $O(r^2)$ by (3), the bounded low band costs $O(r^2)$, and between them the quadratic term integrates $dk/k$ with coefficient tending to $C_*$. The fourth-order error is $O(r^2)$. With fixed marks and Gaussian mollification, take $aK\to0$ and $a/r\to0$ in the respective limits. The multiplier then tends uniformly to one over the contributing band and is bounded by one in the upper tail. At fixed positive $a$ there is no claim of a defect power law beyond the core cutoff.

Both limits in (4) extend to the **actual flow** if the residual vorticity $\omega-\omega_D$ has bounded mean-square gradient, uniformly in the core limit. Indeed its kinetic energy in the band is bounded by $K^{-4}/2$ times the gradient variance contributed above $K$. For the band assertion require also that this gradient tail tends to zero uniformly, automatic for a single limiting residual with finite gradient variance or its mollifications. For the covariance difference the residual has squared increments $O(r^2)$ by the gradient bound alone. Cauchy–Schwarz controls the two cross terms. The band statement avoids inferring a pointwise density from a regularity norm. Distorted angular textures, sharp polar walls or singular elastic stresses can violate these conditions.

## Separating elasticity in a recorded steady state

For each nonzero Fourier mode reconstruct every other force channel by the scalar multiplier $ik\,t\cdot\widehat f/(\xi+\eta k^2)$. Let $z$ consist of the defect, remaining active, polar, elastic and any further vorticity modes, first factoring out the known scalar force coefficients. In particular a molecular field linear in the elastic constants can be evaluated on each stored configuration with unit constants one at a time. Use a common $\xi,\eta$ or replay them as well. For real coefficient vector $c$ and real symmetric cross-power matrix $M=\mathrm{Re}\langle z z^\dagger\rangle$ per area at a given wave number, the measured power is $c^T M c$. Between steady ensembles 0 and 1, put $A_j=c_j c_j^T$ and use the exact split
$$
\Delta S=\mathrm{tr}[(A_1-A_0)(M_1+M_0)/2]
+\mathrm{tr}[(A_1+A_0)(M_1-M_0)/2].
$$
The first term measures direct changes of coefficients at fixed snapshots averaged over the two ensembles. The second measures changes of state statistics at the two fixed coefficient settings. Within it the defect diagonal has the population and pair terms above. Keep its interference with other channels explicitly. The same split applies linearly to energy and unnormalized vorticity covariance by the displayed transforms. This procedure does not remove elastic feedback on the evolving defect distribution. A separate controlled change of dynamics is needed to infer that causal direction.

For a finite band the reference kinetic energy $E_D^{\rm band}$ has an immediate error test. If the measured residual energy there is $E_R^{\rm band}$, then the absolute difference of total and reference energies is bounded by $E_R^{\rm band}+2\sqrt{E_D^{\rm band}E_R^{\rm band}}$. The same bound applies to covariance decrements with the nonnegative multiplier $1-J_0$. Thus two reference predictions separated by more than their combined error bounds fix the sign for the full observable without the limiting assumptions.

[Bray](https://arxiv.org/abs/cond-mat/9501089) discusses defect-induced power laws in phase ordering. [Giomi](https://arxiv.org/abs/1409.1555) studies vortex statistics in active turbulence, and [Pearce et al.](https://arxiv.org/pdf/2411.18214) investigate energy transfer in active nematics. The calculation here is an equal-time response with mixed-charge pair phases. It does not infer dynamical energy flux, a change of the full correlation length, or a quantitative fit to the crossover in Amiri et al. No measured defect ensemble was assumed available.

## Research record

[PC-7420](https://openrsi.foundation/openrsi-physics/commons/p/PC-007420/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks mode transforms by angular quadrature, all ordered charge combinations and both mixed signs, a matched phase flip, the band coefficient, the leading part of the vorticity cusp integral and a synthetic cross-power split.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
