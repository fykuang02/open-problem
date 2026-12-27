# PC-1272 · Inferring voltage variance, spatial contrast and relaxation rates from ion noise

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001272/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I derive three inverse tests for MHz surface noise. The first gives a sharp minimum area-weighted voltage variance from the spectrum and its local frequency slope, with a stronger bound when the slope is stationary. The second quantifies how much microscopic noise contrast is required to survive spatial averaging. The third distinguishes diffusion from local relaxation even for mixtures of rates. Numerical applications use published nominal scales and are **conditional**, since slopes fitted over different intervals are not simultaneous local derivatives.

## 1. Voltage convention and field transfer

Use a planar electrode, coordinates $(x,z)$ on its surface, height $d$, and one-sided spectral density **per Hz** evaluated at $\omega=2\pi f$. For small independent patches let

$$
S_V(\mathbf r,\mathbf r';\omega)=s(\mathbf r,\omega)\delta^{(2)}(\mathbf r-\mathbf r').
$$

A tiling by equal small cells of area $A$ with local voltage spectrum $S_{\rm cell}$ has $s=A S_{\rm cell}$ in this limit. A distance scan alone cannot determine $A$ and $S_{\rm cell}$ separately. The boundary Poisson kernel for voltage is $d/[2\pi(d^2+x^2+z^2)^{3/2}]$. Differentiate along the **in-plane** trap axis $z$ and square. This gives

$$
S_{E,z}=\int \frac{9d^2z^2}{4\pi^2(d^2+x^2+z^2)^5}s(\mathbf r,\omega)\,d^2r
=\frac{3}{32\pi d^4}\bar s_d(\omega),
$$

where the bar denotes averaging by the normalized positive kernel centered under the ion. For a homogeneous plane the normal field spectrum is twice this. For axial heating of a singly charged ion of mass $M$, $S_{E,z}=4\hbar M\omega\,\dot{\bar n}/e^2$. Thus a heating-rate frequency exponent is larger than the field exponent by one. See the [Brownnutt et al. review](https://arxiv.org/abs/1409.6572) and [Sägesser et al., Supplement Eqs. (S9)–(S12)](https://arxiv.org/pdf/2412.17528#page=15).

## 2. Sharp voltage-variance bounds for relaxation noise

Suppose each local autocovariance is a positive mixture of exponentials of correlation time $\tau$. Spatial averaging preserves this model. With $dV(\tau)$ the averaged area-weighted variance measure, $V=\int dV$, the one-sided spectrum is

$$
\bar s_d=\int \frac{4\tau}{1+\omega^2\tau^2}\,dV(\tau).
$$

Use spectral contributions divided by $\bar s_d$ as probability weights, and write $X=2\omega^2\tau^2/(1+\omega^2\tau^2)$. Then

$$
\alpha=-\partial_{\log\omega}\log\bar s_d=\langle X\rangle,\qquad
\alpha'=\partial_{\log\omega}\alpha
=\alpha(2-\alpha)-2\operatorname{Var}(X).
$$

Indeed the derivative of $X$ is $X(2-X)$, while differentiating the normalized weights adds $-\operatorname{Var}(X)$. Inverting the weights gives

$$
V=\frac{\omega\bar s_d}{2}
\left\langle\frac{1}{\sqrt{X(2-X)}}\right\rangle
\ \ge\
\frac{\omega\bar s_d}{\sqrt{2[\alpha(2-\alpha)+\alpha']}}
\ \ge\
\frac{\omega\bar s_d}{2\sqrt{\alpha(2-\alpha)}} .
\tag{1}
$$

The first bound is Jensen's inequality applied to the positive variable $X(2-X)$ and its inverse square root. The second uses the nonnegative variance. With only a slope, equality is attained by a single rate. With a feasible slope and derivative, put $u=[\alpha(2-\alpha)+\alpha']/2>0$ and take the two values $X=1\pm\sqrt{1-u}$ with probabilities chosen to average to $\alpha$. Feasibility ensures that they bracket $\alpha$. Both have the same $X(2-X)$, so the spectral weights equal the variance fractions and give equality in the first bound. A single value suffices if the roots coincide. The formulas concern a single frequency. Matching an extended band is more restrictive.

For a locally flat exponent $\alpha=1.7$ at 2.6 MHz the least-variance mixture has correlation times **16.59 ns and 225.85 ns**, with 90.55% of the variance in the slower component. This does not establish two microscopic species. As another explicit family, a density $dV/d\log\tau\propto\tau^{\alpha-1}$ over a broad range gives $\bar s_d\propto\omega^{-\alpha}$ between cutoffs by rescaling $\omega\tau$, for $0<\alpha<2$. Thus different distributions can reproduce different exponents. [Foulon et al.](https://arxiv.org/abs/2107.01177) give a distinct microscopic calculation involving correlated adsorbates.

## 3. A spatial bound and an absolute scale

The [scanning gold-electrode experiment, Fig. 2 and text on p. 4 of the preprint](https://arxiv.org/pdf/2412.17528#page=4) gives axial heating rates at $d=75$ micrometers of $2.3\pm0.2$ phonons/s at the center and $0.6\pm0.2$, $1.3\pm0.2$ at the two points displaced by 100 micrometers along $x$. The axial frequency is 2.6 MHz. The same experiment finds a near-surface field exponent around 1.7 and a large-height exponent around 0.6. Its [axial background model, Eq. (S19)](https://arxiv.org/pdf/2412.17528#page=17) includes a constant spatial floor around $1.1\times10^{-16}$ in $\mathrm{V^2\,m^{-2}\,Hz^{-1}}$.

**Spatial averaging test.** For a fixed frequency let $0<s_{\min}\le s(\mathbf r)\le\kappa s_{\min}$. In units of $d$ put $D=100/75$ and define normalized kernels

$$
K_0=\frac{24 z^2}{\pi(1+x^2+z^2)^5},\qquad
K_D=K_0(x-D,z).
$$

If the surface signal ratio is at least $R>1$, integrate $(K_0-RK_D)s$ and maximize the result pointwise by choosing the larger voltage noise wherever the difference is positive. This proves the sharp bound

$$
\kappa\ge1+\frac{R-1}{\int(K_0-RK_D)_+\,dx\,dz}.
$$

Equality uses a two-valued map. The positive set up to a null line is the disk centered at $(-D/(t-1),0)$ with squared radius $D^2/(t-1)^2+D^2/(t-1)-1$, $t=R^{1/5}$. The measured rate ratios are $3.833\pm1.321$ and $1.769\pm0.313$, using independent linear error propagation for each ratio (they share the central measurement). The corresponding contrast bounds are **4.99 and 1.97**. Moving the ratios down and up by one propagated standard error gives 2.99 to 7.19 and 1.56 to 2.39 for the respective bounds. These are sensitivity ranges. The value 5.25 pertains only to a hypothetical exact $R=4$. Adding a common positive floor to both points can only reduce the measured ratio. If patches have common area, this is also a constraint on their voltage spectra. Without a positive lower envelope the contrast is unbounded. Trap edges and gaps that alter the planar response require recomputing the two kernels.

**Nominal magnitude test.** For a numerical scenario keep only the surface and spatially constant floor $F$ above, treating Johnson and other position-dependent terms as negligible or removed. Assume local exponents at 2.6 MHz equal the reported fit scales $\alpha_{\rm tot}=1.7$, $\alpha_F=0.6$. Write the surface contribution at the central point as $yF$. Then the surface exponent is $\alpha_s=1.7+1.1/y$. The relaxation model requires $\alpha_s<2$, hence $y>11/3$. A common floor can be subtracted from the central measurement under this model.

For the axial mode of a singly charged beryllium-9 ion use the one-sided field convention $S_E=4m\hbar\omega\dot{\bar n}/e^2$, taking $m=9.012$ atomic mass units. With $\dot{\bar n}=2.3$ phonons/s one obtains $y=S_E/F-1=83.00$ and $\alpha_s=1.7133$. The old free minimization at $y=5.407$ would require a rate of only 0.175 phonons/s and is inapplicable. For $C=32\pi d^4/3$, the mean area spectrum $CFy$ is $9.68\times10^{-30}\ \mathrm{V^2\,m^2\,Hz^{-1}}$. Substitution in (1) gives

$$
 V\ge\frac{CF\omega y}{2\sqrt{\alpha_s(2-\alpha_s)}}
 \simeq 1.128\times10^{-22}\ \mathrm{V^2\,m^2}.
$$

For a common patch area of one square micrometer the nominal kernel-averaged rms lower bound is 10.62 microvolts. Varying only the central rate from 2.1 to 2.5 changes this bound from 10.15 to 11.07 microvolts. The floor, local slopes, geometry and patch area are held fixed. This sensitivity check does not capture model uncertainty.

## 4. Can a distribution of diffusion constants explain the exponents?

As a separate homogeneous model, take equilibrium spatial Fourier components with static weights proportional to $e^{-\ell^2 k^2}$ and relaxation rates $g=\nu+D_{\rm diff} k^2$. Allow arbitrary nonnegative mixtures with $\nu,D_{\rm diff}\ge0$, not both zero, and $\ell\le\ell_{\max}$. The in-plane field spectrum integrates positive terms proportional to

$$
k^3 e^{-2kd-\ell^2 k^2}\frac{g}{\omega^2+g^2}\,dk.
$$

Use these contributions as probability weights including the mixture. Put $X=2\omega^2/(\omega^2+g^2)$, $Y=D_{\rm diff} k^2/g$. Differentiating in frequency gives $\alpha=\langle X\rangle$ for the surface component. Changing variables to $kd$ before differentiating in distance gives

$$
\beta=-\partial_{\log d}\log S_E
=4+2\langle Y(X-1)-\ell^2 k^2\rangle .
$$

For pointlike pure diffusion this implies $\beta=2+2\alpha$ even with a broad distribution of diffusion constants. More generally $Y(X-1)\ge Y-(2-X)$. In each mixture component the weight divided by $k^5e^{-2kd}$ decreases in $k$, since $g/k^2$ decreases weakly and the denominator increases. Consequently $\langle k^2\rangle\le42/(4d^2)$ by comparison to that gamma density. Thus

$$
\langle Y\rangle\le2-\alpha+(\beta-4)/2+10.5(\ell_{\max}/d)^2 .
$$

At nominal local surface slopes $(1.7,4)$ the pointlike model permits at most 0.30 for the noise-weighted diffusive fraction of the relaxation rate. Pure diffusion would require $\ell_{\max}/d\ge0.258$ in this Gaussian family. In contrast the [niobium trap, Figs. 2–3](https://arxiv.org/pdf/1712.00188#page=3) reports central exponents $(1.4,3.9)$ at room temperature and $(1.3,4.0)$ when cooled, yielding illustrative pointlike caps 0.55 and 0.70. These are tests of **coincident local slopes**. Spatial variation seen in the scanning experiment, technical noise, or fitting over different ranges can prevent identification of the slopes with the homogeneous derivatives.

## Verification and scope

Run `python -B -I -X utf8 check.py` with SciPy. It constructs slope-and-curvature extremizers, checks the magnitude minimization, integrates the positive disk and tests the diffusion identities using independent frequency and height differences. The constraints distinguish candidate rate laws. A microscopic prediction for a given surface still needs a measured patch size or spatial covariance, a noise-background characterization and microscopic switching or diffusion parameters.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
