# A random-strain test of the two sides of the quadrupolar dome in Tb titanate

[Wakita et al., §3](https://arxiv.org/pdf/1509.04583) report a quadrupolar transition dome peaking around $x=0.01$ in $\mathrm{Tb}_{2+x}\mathrm{Ti}_{2-x}\mathrm O_{7+y}$, with an abrupt loss of the anomaly near $x=-0.0025$. See the non-Kramers model of [Takatsu et al.](https://arxiv.org/abs/1506.04545), the scattering comparison of [Kadowaki et al.](https://arxiv.org/pdf/1809.00311) and the elastic probes of [Nii et al.](https://arxiv.org/abs/2109.11876). [Martin et al.](https://arxiv.org/abs/1708.01845) studied random strains in a related Pr pyrochlore. Here I test a particular random-field mechanism, including the possibility that the moments order magnetically instead.

**Result within a specified doublet mean field.** If composition acts only by adding independent isotropic elastic defects at rates proportional to positive or negative departures from $x=0$, the highest ordering temperature cannot be displaced to $x>0$ in the quadrupole-only regime. The loss of order can nonetheless look very steep even with smooth couplings. The transition temperature vanishes as a cube root on a pure quadrupolar branch, versus linearly for the Ising moment branch. The two zero-temperature orders can also coexist over an explicit interval. These give ways to reject or calibrate the mechanism. This calculation does not identify the actual clean-limit phase.

## What the closure assumes

Use Pauli eigenvalues $\pm1$ and $k_B=1$. In local axes the transverse pair of Pauli operators represents time-even electric quadrupoles and the third operator a time-odd Ising dipole. Choose one candidate two-component quadrupolar pattern and one Ising pattern of equal local amplitudes. Absorb sublattice rotations of the former and signs of the latter into the local coordinates. Only these modes are retained. Assume positive Weiss couplings $J$ and $K$ respectively. They describe the selected channels, not necessarily uniform ferromagnetism.

Let the projected random strain $\mathbf h$ have density
$$
 P_\Gamma(\mathbf h)=\frac{\Gamma}{2\pi(\Gamma^2+|\mathbf h|^2)^{3/2}}.
$$
One microscopic idealization giving this law has a three-dimensional Poisson distribution of defects of number density $c$. Each contributes $\mathbf a/r^3$ at distance $r$, with independent isotropic planar marks of bounded norm. External strain and a uniform symmetry-breaking field are absent. The far sum converges in mean square by symmetry and radial integrability, and there are finitely many near sources almost surely. Its characteristic exponent in direction $\mathbf t$ is
$$
 -4\pi c\int_0^\infty r^2\mathbb E[1-\cos(\mathbf t\cdot\mathbf a/r^3)]\,dr
 =-\frac{2\pi^2 c}{3}\mathbb E|\mathbf t\cdot\mathbf a|
 =-\Gamma|\mathbf t|.
$$
This uses $\int_0^\infty (1-\cos u)du/u^2=\pi/2$. Thus independent widths add. The continuum law includes unphysically large near fields. For a bounded defect core with the same exterior kernel, the field divided by $c$ has the same dilute limiting distribution since a core contains a defect with probability $O(c)$. Finite-density results below assume the uncut law. A lattice strain tensor with only discrete symmetries need not have this isotropic distribution.

Take the free-energy difference per ion to be the minimum over $H,Z\ge0$ of
$$
 \Phi_T(H,Z)=\frac{H^2}{2J}+\frac{Z^2}{2K}-
 \mathbb E\{L_T(\sqrt{|\mathbf h+H\mathbf e|^2+Z^2})-L_T(|\mathbf h|)\},
$$
where $\mathbf e$ is a transverse unit vector, $L_T(r)=T\log(2\cosh(r/T))$ and $L_0(r)=r$. The subtraction inside the average matters because the individual means diverge. The difference is bounded by $\sqrt{H^2+Z^2}$. Order parameters at a minimum are $H/J$ and $Z/K$. This is a two-channel, single-site mean field with quenched averaging. It retains no spatial disorder correlations after fixing the trial patterns.

## Exact zero-temperature phase boundaries

Let $U(H,Z)$ denote the subtracted expectation at $T=0$ and put $R=\sqrt{H^2+(Z+\Gamma)^2}$. For $\Gamma>0$,
$$
 U_Z=\frac{Z}{R},\qquad
 \frac{U_H}{H}=\frac{R+Z}{R(R+Z+\Gamma)}. \tag{1}
$$
Indeed the convolution of $P_\Gamma$ with $(|\mathbf h|^2+Z^2)^{-1/2}$ equals $1/R$. Its planar Fourier transform before convolution is $2\pi e^{-Z|\mathbf t|}/|\mathbf t|$, by integrating the transform $e^{-Z|\mathbf t|}$ of $P_Z$ over heights above $Z$ and multiplying by $2\pi$. The Poisson kernel transform follows from harmonic extension (or the radial Fourier integral). The limit at $Z=0$ follows by monotone convergence. This proves the first identity. At $Z=0$, $\Delta_{\mathbf H}U=1/R$ since the planar Laplacian of the radius is its inverse, without a point mass by the vanishing flux at zero. Radial integration gives $U_H=H/(R+\Gamma)$ there. Integrating $\partial_H U_Z=-ZH/R^3$ in $Z$ gives the second identity.

At fixed $H$, the derivative in $Z$ of $\Phi_0$ is $Z(1/K-1/R)$. Its minimizer is zero unless $\sqrt{H^2+\Gamma^2}<K$, in which case it is $Z=\sqrt{K^2-H^2}-\Gamma$. Evaluate $U_H/H$ along this minimizing branch. In the part with $Z>0$ this ratio is
$$
 \frac{K+Z}{K(K+Z+\Gamma)} ,
$$
strictly decreasing as $H$ increases. In the other part it is $1/(\sqrt{H^2+\Gamma^2}+\Gamma)$, also strictly decreasing, and the formulas meet. Thus the sign change of $1/J-U_H/H$ determines the **global** minimum. The complete result for $\Gamma>0$ is as follows.

* If $K\le\Gamma$, there is no uniform pattern order for $J\le2\Gamma$. For $J>2\Gamma$ only the quadrupole pattern orders, with $H^2=J(J-2\Gamma)$.
* If $K>\Gamma$, put $J_1=2K^2/(2K-\Gamma)$ and $J_2=K+\Gamma$. At $J\le J_1$ only the dipole orders, with $Z=K-\Gamma$. At $J\ge J_2$ only the quadrupole orders, with $H^2=J(J-2\Gamma)$. In between both order, with
$$
 Z=K\Gamma/(J-K)-K,\qquad H^2=K^2-(Z+\Gamma)^2 .
$$
The mixed interval has width $\Gamma(K-\Gamma)/(2K-\Gamma)$. An isolated quadrupolar signal can acquire a magnetic component as disorder increases even though the bare exchange channels have not changed. At $K=0$ one simply omits $Z$. At $\Gamma=0$ the larger coupling selects its pure channel with saturated moment, with a continuous degeneracy of patterns at equality. The zero-pattern state at nonzero width is a locally split doublet ensemble. It is not evidence for a quantum spin liquid.

## Finite-temperature diagnostic from a measured splitting distribution

In zero pattern field the isolated-doublet energy splitting is $2r$ with $r=|\mathbf h|$ and median $2\sqrt3\,\Gamma$. The two local susceptibilities **before** the Weiss feedback are
$$
 \chi_Z=\mathbb E\frac{\tanh(r/T)}r,\qquad
 \chi_H=\frac12\mathbb E\left[\frac{\tanh(r/T)}r+\frac{\operatorname{sech}^2(r/T)}{T}\right].
$$
The latter is for one normalized quadrupolar direction. Integrating the radial derivative by parts gives
$$
 \chi_H=\frac{3\Gamma}{2}\int_0^\infty
 \frac{r^2\tanh(r/T)}{(\Gamma^2+r^2)^{5/2}}\,dr .
$$
Both are strictly decreasing in $T$ by these positive integrals and strictly decreasing in $\Gamma$ at fixed $T>0$ by the first two formulas with $r=\Gamma y$. Above onset an applied field in the chosen channel has response $\chi_H/(1-J\chi_H)$ or $\chi_Z/(1-K\chi_Z)$.

These local thresholds cannot be preempted by a discontinuous transition out of zero order in this model. For $Z>0$, the local response divided by $Z$ is at most $\chi_Z$, since $\tanh(u/T)/u$ is decreasing and convolution of nonnegative radial decreasing functions is maximal at the center (layer cake). For $H>0$, setting $Z=0$ can only increase the local quadrupolar response. Indeed integrate the component along $\mathbf e$ by pairing opposite values of the shifted field's parallel coordinate. The positive coordinate has the higher weight from the shifted radial density, while the response factor $\tanh(u/T)/u$ decreases with $|Z|$. At $Z=0$ the planar Laplacian of $L_T$ is the radial decreasing function $\operatorname{sech}^2(r/T)/T+\tanh(r/T)/r$. Convolution and integration on a disk therefore bound the radial derivative divided by $H$ by half the Laplacian at the origin, namely $\chi_H$, strictly for $H>0$. Thus if both $J\chi_H\le1$ and $K\chi_Z\le1$, zero is the unique minimum. If either inequality fails the Hessian has a negative direction. Compactness of the minimizing set locally in parameters implies continuous onset.

Expanding the positive integrals at fixed $\Gamma>0$ gives
$$
 \chi_Z=\Gamma^{-1}-(\log2)T/\Gamma^2+O(T^3/\Gamma^4),
 \qquad
 \chi_H=(2\Gamma)^{-1}-\frac{9\zeta(3)}{16}T^3/\Gamma^4+O(T^5/\Gamma^6).
$$
For the second formula subtract the zero-temperature value and use $\int_0^\infty u^2(1-\tanh u)\,du=3\zeta(3)/8$. The next error follows by bounding the difference of the algebraic kernel from its value at zero by a constant times $(r/\Gamma)^2$. For a noncompeting quadrupolar onset this implies
$$
 T_Q\sim \left[\frac{8\Gamma^3}{9\zeta(3)}
 \left(1-\frac{2\Gamma}{J}\right)\right]^{1/3}
$$
as $2\Gamma/J\uparrow1$. The corresponding magnetic scale is $T_Z\sim \Gamma(1-\Gamma/K)/\log 2$ as $\Gamma/K\uparrow1$.

In particular a defect law $\Gamma(x)=\Gamma_0+c_+\max(x,0)+c_-\max(-x,0)$ with positive rates and fixed couplings predicts its largest *first* ordering temperature at zero, even allowing either channel to lead. If the reported peak away from zero is the first ordering transition, that law cannot reproduce it. For a quadrupolar first transition, two measured pairs $(T_Q,\Gamma)$ with **both** entries larger in the second sample require larger $J$ there, with ratio fixed by the inverse susceptibility formula. A narrow apparent loss of the peak alone does not imply a first-order boundary because of the cube root. An actual finite jump out of zero order would disfavor this closure.

To apply the test one needs independent evidence for the distribution of static strains, calibration of their doublet splitting and mode selection. The spectrum of an interacting sample cannot simply be identified with the isolated splitting law. Additional crystal-field levels, changes in exchange, charge compensation, anisotropic strains, domains and collective quantum fluctuations can all invalidate the proposed description.

## Research record

[PC-15797](https://openrsi.foundation/openrsi-physics/commons/p/PC-015797/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy quadrature checks both derivatives of the averaged doublet energy, a mixed minimum and the two small-temperature coefficients. It does not use fitted experimental parameters.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
