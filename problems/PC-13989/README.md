# PC-13989 · Predicting the second synthetic-spin Bragg curvature from the stationary line

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013989/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I derive a test of a microscopic explanation for the small second-branch mass shift. When the dimer self-energy depends on momentum solely through the pair collision energy, the **entire zero-momentum spectral line fixes the finite-momentum line**. In particular a nearly bare mass with a small residue is a restrictive combination even in the presence of damping. Separately, an explicit one-loop calculation gives a ratio $13/16$ of inverse-mass losses between branches 2 and 1 in a projected weakly interacting gas. The nearly resonant $2+0\to1+1$ channel partly *undoes* the suppression from reduced axial overlap.

These are quantitative constraints and limiting-model results. The strong-coupling data require a calibrated spectral line or a more complete self-energy before a mechanism can be assigned.

## 1. Line transport at fixed collision energy

The [experimental preprint, Fig. 4 and Supplement Eqs. (S49)–(S52)](https://arxiv.org/pdf/2511.03569#page=14) compares Bragg and trap modulation spectroscopy with a quasi-2D scattering calculation. See also the [published paper](https://doi.org/10.1103/m5qj-j8bm). Write $m$ for the dimer mass, $\hbar=1$, $y=p^2/(2m)$, and take the retarded, unit-normalized Green function in one branch. The diagonal form in those supplemental equations has the structure

$$
G_y(z)=[z-E_0-y-f(z-y/2)]^{-1}.
$$

The factor $1/2$ is the center-of-mass recoil of two equal masses. This assumes momentum-independent vertices and no further momentum dependence in the self-energy, including that from medium propagators. It allows any energy dependence and complex boundary values. Direct elimination gives

$$
G_y(z)=\frac{G_0(z-y/2)}{1-(y/2)G_0(z-y/2)},\qquad
\partial_y G_y=\tfrac12 G_y^2-\tfrac12\partial_z G_y .
$$

Thus for a simple continued pole at zero momentum with residue $Z$, its energy derivative in $y$ is $(1+Z)/2$. For a real stable pole with $0<Z\le1$, a bound $m^*/m\le1+\epsilon$ requires $Z\ge(1-\epsilon)/(1+\epsilon)$. A stronger statement such as $m^*/m>2$ for the first branch cannot arise from this real-pole model. The restriction need not apply to a complex resonance maximum or to the experimental finite fitting interval.

An actual spectral maximum has a distinct test. Write $A(\omega)=-\operatorname{Im} G_0(\omega+i0)/\pi$ and let $\omega_*$ be a smooth nondegenerate local maximum. Assume a twice continuously differentiable boundary Green function near it and a smooth enough spectral density there for the differentiated Hilbert transform. Denote the nearby maximum at recoil $y$ by $\omega_*(y)$. Differentiating the stationarity equation with the previous transport identity gives

$$
\begin{aligned}
\frac{m}{m_{\rm peak}}=\omega_*'(0)
&=\frac12-\frac{\operatorname{Im}G_0}{\operatorname{Im}G_0''}
                   \operatorname{Re}G_0'\\
&=\frac12-\frac{A(\omega_*)}{A''(\omega_*)}
\int_{\mathbb R}\frac{A(\omega_*)-A(\epsilon)}
                         {(\omega_*-\epsilon)^2}\,d\epsilon .
\end{aligned}
$$

The first line evaluates the functions at $\omega_*$. Here $\operatorname{Im}G'_0=0$, and the spectral representation gives the subtracted integral by differentiating the principal value. The integrand is locally bounded because the first derivative vanishes. Discrete weight away from the peak enters the negative part of the integral as a measure. A Lorentzian of weight $Z$ in isolation gives $(1+Z)/2$, but other spectral weight can change the prediction.

This test does not require arbitrary completion of the unmeasured wings. For a symmetric window of radius $R$ let the calibrated missing mass be $w$. Add $2A(\omega_*)/R$ to the integral computed over the window. The resulting upper estimate exceeds the true integral by between zero and $w/R^2$. Multiplication by $-A/A''>0$ gives an explicit mass-slope interval. A line with 65% weight in a narrow Lorentzian of half-width 0.21 and the rest in a concentric broad one of half-width 1.5 gives $m/m_{\rm peak}=0.85267$ in the common energy unit. This is a test profile, not experimental input.

To compare the two spectroscopies, remove the trap-modulation matrix element and finite-pulse broadening, normalize the second-mode injection spectrum, reconstruct $G_0$ and apply the fractional transformation above. Then apply the actual Bragg response and fitting procedure to the predicted spectrum. This separates line-shape bias from extra momentum dependence. An unconstrained Lorentzian area or a Bragg signal with appreciable frequency-dependent vertices cannot simply be substituted into the sum rule.

## 2. A microscopic channel calculation

Consider a distinct benchmark. Project a dilute gas of pointlike bosonic dimers with a weak repulsive contact interaction onto resonant harmonic-oscillator processes. Use a common effective 2D coupling $g>0$ at the bath scale, condensate density $n$, and $\mu=ng\ll\omega_z$. In-plane kinetic energy is $e_k=k^2/(2m)$. Use Bogoliubov phonons in the bath and mean-field dispersions of the excited modes inside second-order diagrams. This is a one-loop model, not a term to add to a resummed two-body ladder containing the same processes. See [Peña Ardila et al.](https://arxiv.org/abs/1907.01533) for the distinct two-dimensional impurity problem.

Normalize axial integrals by $I_{0000}$, so $I_{abcd}=\int\phi_a\phi_b\phi_c\phi_d/\int\phi_0^4$. In oscillator units $\phi_1/\phi_0=\sqrt2 x$, $\phi_2/\phi_0=(2x^2-1)/\sqrt2$. The relevant Gaussian moments are $\langle x^2\rangle=1/4$ and $\langle x^4\rangle=3/16$. Thus

$$
a_1=2I_{1100}=1,\quad a_2=2I_{2200}=3/4,\quad
I_{1120}=1/(4\sqrt2),\quad I_{0020}=-1/(2\sqrt2).
$$

The two elastic contractions produce the factor two in $a_j$. Removing a bath atom gives offsets $(a_j-1)\mu$ relative to $j\omega_z$. Therefore the 2 branch lies $\Delta=\mu/4$ below the threshold for a pair of 1 excitations at zero momentum. Axial parity permits conversion to this pair. Unlike the lower $0+0$ channel, this pair is **closed** near zero momentum at these mean-field energies.

Define the inverse-mass loss $\delta_j=1-m/m_j^*$. At this order evaluate the self-energy on shell and take minus its slope in $y$. In the elastic channel the squared phonon vertex is $n g^2a_j^2 e_k/\omega_k$ with $\omega_k=\sqrt{e_k(e_k+2\mu)}$. The on-shell denominator is $-(\omega_k+e_k)+p\cdot k/m$. The angular average of the linear term vanishes and $\langle(p\cdot k)^2\rangle=p^2 k^2/2$. Consequently

$$
\delta_{j,\rm ph}=
\frac{n g^2 a_j^2}{m}
\int\frac{d^2k}{(2\pi)^2}
\frac{k^2 e_k}{\omega_k(\omega_k+e_k)^3}
=\frac{m g}{8\pi}\,a_j^2.
$$

The radial integral uses $e_k=\mu(\cosh u-1)$, giving $\int_0^\infty e^2\,de/[\omega_e(\omega_e+e)^3]=1/(8\mu)$. The expansion at small subsonic momentum is dominated since $k/(\omega_k+e_k)$ is bounded.

For two identical outgoing 1 excitations the interaction vertex in the Hamiltonian is $g\sqrt n I_{1120}$ multiplying an ordered pair creation sum. The two Wick contractions give a squared factor $2n g^2 I_{1120}^2=ng^2/16$. With individual momenta $p/2\pm k$ the on-shell denominator is $-\Delta-k^2/m+y/2$. Therefore

$$
\delta_{2,11}=\frac{n g^2}{32}\int \frac{d^2k}{(2\pi)^2}
             \frac{1}{(\Delta+k^2/m)^2}
=\frac{mg}{32\pi}.
$$

The mass integrals are ultraviolet convergent. Their ratio in this projected model is

$$
\frac{\delta_{2,\rm ph}+\delta_{2,11}}{\delta_{1,\rm ph}}
=\frac{9}{16}+\frac14=\frac{13}{16}.
$$

The factor is much closer to unity than the overlap-only prediction. It cannot explain an almost flat second branch by itself.

## 3. Sign of a lower open channel

For comparison approximate the outgoing $0+0$ particles at large relative momentum as free, with available energy $E\simeq2\omega_z\gg\mu$. Their squared factor is $C_0=ng^2/4$. Integrating $C_0/(E+y/2-k^2/m+i0)$ over the same two-dimensional measure gives, after removing a real constant in the infinite-cutoff limit,

$$
\Sigma_{00}=\frac{m C_0}{4\pi}\big[\log((E+y/2)/E_{\rm ref})-i\pi\big].
$$

Consequently the width $\Gamma_{00}=-2\operatorname{Im}\Sigma_{00}$ and the on-shell curvature correction satisfy

$$
\delta_{2,00}=-\frac{\Gamma_{00}}{4\pi E},\qquad
\frac{\delta_{2,00}}{\delta_{2,11}}=-\frac{\mu}{E}.
$$

The open channel acts in the opposite direction but is small in this limit. Other off-resonant channels, finite-range effects and Bogoliubov corrections at large momentum are not included at this subleading accuracy. A density-dependent strong-coupling vertex or a broad, overlapping resonance could invalidate the model. Neither the optical linewidth nor a real positive pole residue is assumed to follow from the experimental fit.

Run `python -B -I -X utf8 check.py` with SciPy. It checks the oscillator factors by quadrature, both mass integrals, the open-channel sign and the spectral slope by independently tracking maxima in broadened two-component lines.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
