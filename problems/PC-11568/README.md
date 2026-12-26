# PC-11568 · Equal quartic core spectra with different transverse Rayleigh coefficients

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011568/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I obtain an analytic test of whether a quasi-localized density alone can predict sound damping. In a two-dimensional dilute harmonic inclusion model, even fixing both the statically relaxed core frequency distribution and the clamped elastic contrast leaves the transverse Rayleigh coefficient undetermined. The leading coefficient is proportional to the **second moment of the relaxed scattering amplitude**. With perfect static compensation the leading damping instead scales as $\omega^6$ despite a nonzero quartic density of soft cores. This is an exact calculation of the single-inclusion contribution, with no expansion in its coupling.

[Yixiong Chen, #7815](https://github.com/OpenRSI-Foundation/physics-commons/issues/7815) reports a numerical relation across atomistic models combining a plane-wave term and a count of pseudoharmonic modes. [Mahajan and Pica Ciamarra](https://arxiv.org/abs/2211.01137) study fluctuations in mass-spring networks. [Flenner and Szamel](https://arxiv.org/abs/2406.18667) and their [review](https://arxiv.org/abs/2505.04026) address damping with and without identifiable defects. Here I vary how the internal coordinate relaxes the local strain. The result explains a possible breakdown of transferring a count-based fit, without testing the reported empirical coefficients or identifying the atomistic modes with the model coordinates.

## 1. A stable inclusion with a calibrated soft spectrum

Use an isotropic elastic continuum of unit mass density with speeds $c_L,c_T>0$, disk cutoff $|k|<1$ and Fourier measure $d^2k/(2\pi)^2$. The inclusion samples a traceless strain $e=D_{ij}\partial_i u_j$ at its center. The tensor $D$ is a uniformly rotated $\mathrm{diag}(1,-1)$. For either polarization the squared strain form factor averages to $k^2/2$. The free strain resolvent with $z=(\omega+i0)^2$ is

$$
P(z)=\sum_{a=L,T}\frac{1}{4\pi}\int_0^1\frac{k^3\,dk}{c_a^2 k^2-z}
=P_0+\sum_a\frac{z}{8\pi c_a^4}\log\frac{c_a^2-z}{-z},
\quad P_0=\sum_a\frac{1}{8\pi c_a^2}.
$$

Use the upper half-plane continuation, so $\operatorname{Im}P=C\omega^2$ below both cutoffs with $C=\sum_a1/(8c_a^4)$.

Give each inclusion a unit-mass internal coordinate $X$ with additional potential

$$
\frac12\Omega^2 X^2-g\Omega X e+\frac12 s e^2
=\frac12(\Omega X-ge)^2+\frac12 r e^2,\qquad 0\le r=s-g^2<s.
$$

This is stable even for multiple inclusions. The clamped strain coefficient is $s$, while the relaxed one is $r$. Minimizing the host energy at fixed $X$ uses the statically clamped strain compliance $P_0/(1+sP_0)$ and gives the single-inclusion relaxed stiffness $\Omega^2/M_0$, where

$$
M(z)=\frac{1+sP(z)}{1+rP(z)},\qquad M_0=M(0).
$$

Draw $\ell$ on $(0,1)$ with density $5\ell^4$, then set $\Omega=\sqrt{M_0}\ell$. This fixes the entire distribution of relaxed core stiffnesses for every $r$. This definition concerns static curvature at a fixed internal displacement. The actual spectral measure of that coordinate in the coupled system is computed below.

## 2. Full mixing and the two spectral laws

Eliminating $X$ yields the separable contrast $v=s-g^2\Omega^2/(\Omega^2-z)$. Summing repeated scattering at this inclusion and separately taking the internal Schur complement give

$$
T=\frac{v}{1+Pv}=\frac{r}{1+rP}
-\frac{g^2 z}{(1+rP)^2(\Omega^2-Mz)},\qquad
G_X=\frac{M}{\Omega^2-Mz}.
$$

In particular $-\operatorname{Im}T=(\operatorname{Im}P)|T|^2$ for the scattering boundary value away from isolated removable points. For a homogeneous random distribution of dilute independent inclusions let $\Gamma_T^{[1]}$ be the transverse **amplitude** attenuation per unit areal density in the independent-scattering term. At fixed frequency, an inclusion contributes the forward matrix element $k^2\langle T\rangle/2$ after angular averaging. Expanding the pole of $c_T^2k^2-z+n k^2\langle T\rangle/2$ to first order in density $n$ at $k=\omega/c_T$ gives

$$
\Gamma_T^{[1]}=-\frac{\omega}{4c_T^2}\operatorname{Im}\langle T\rangle.
$$

The intensity attenuation convention would double this. Take the dilute coefficient first, then the low-frequency limit. There is no assertion of a density-uniform pole expansion in a finite-concentration glass.

A pointwise low-frequency expansion at fixed inclusion stiffness could miss a resonant subset. Integrate exactly instead. Set $u=zM/M_0$ and

$$
I(u)=\int_0^1\frac{5\ell^4}{\ell^2-u}\,d\ell
=5\left[\frac13+u+\frac{u^2}{2\sqrt u}
\left(\log\frac{1-\sqrt u}{1+\sqrt u}+i\pi\right)\right].
$$

Here $u$ is near the positive axis from above. Polynomial division proves the identity. The averaged expressions follow by replacing $1/(\Omega^2-Mz)$ in both formulas by $I(u)/M_0$. Since $u=\omega^2+O(\omega^4|\log\omega|)$ and $\operatorname{Im}u=O(\omega^4)$,

$$
\operatorname{Im}I(u)=\frac{5\pi}{2}\omega^3+O(\omega^4).
$$

Thus for $r>0$ the first term of $T$ supplies the full leading damping,

$$
\lim_{\omega\downarrow0}\frac{\Gamma_T^{[1]}}{\omega^3}
=\frac{C}{4c_T^2}\left(\frac{r}{1+rP_0}\right)^2.
$$

For $r=0$ the first term vanishes identically, the prefactor of $zI$ is real, and

$$
\Gamma_T^{[1]}=\frac{5\pi s}{8c_T^2 M_0}\omega^6+O(\omega^7).
$$

At the same time the original coupled spectrum projected onto the internal coordinate obeys

$$
\frac{2\omega}{\pi}\operatorname{Im}\langle G_X\rangle
=\frac{10 C g^2}{3\pi M_0(1+rP_0)^2}\omega^3
 +5\omega^4+o(\omega^4).
$$

Indeed $\operatorname{Im} M=g^2\operatorname{Im}P/|1+rP|^2$. The cubic acoustic admixture can dominate the quartic term even when the Rayleigh coefficient vanishes. Subtracting this explicitly computed contribution leaves the **same** quartic spectral coefficient in all cases.

## 3. Transfer between samples

With independent types of inclusion, each calibrated in this way and with finitely many values of $r$, the separated quartic coefficient per area is $A_4=5n$ to first density order. The corresponding first-order damping coefficient is

$$
B_3=\frac{C A_4}{20 c_T^2}\,
\mathbb E\left[\left(\frac{r}{1+rP_0}\right)^2\right].
$$

Consequently changing only the concentration at fixed contrast law produces proportionality, whereas changing the law at fixed concentration can eliminate it. The quantity to compare across models is a **relaxed elastic scattering contrast**, including its distribution. A static test in this model is to impose a shear and compare the induced dipole after and before releasing the internal coordinate. The clamped coefficient alone would predict the same scattering for every member of the family. A plane-wave estimator constructed from a full atomistic Hessian may contain additional information.

Run `python -B -I -X utf8 check.py` with SciPy. It integrates the squared scattering amplitude across the narrow resonances independently of the closed complex integral. At $c_T=1$, $c_L=1.8$ and $s=2.6$, taking $r=0.3$ versus $1$ changes the Rayleigh coefficient from 0.002986 to 0.030923 at fixed core law. The check also tests the sixth-power case and the quartic residual after subtracting the acoustic term. Whether the required contrast moment follows annealing or interaction changes in particular structural glasses remains open.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
