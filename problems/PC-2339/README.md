# PC-2339 · An exact two-body susceptibility bias and a retuned finite-size path

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002339/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I obtain the first non-ideal coefficient of the spherical-minus-full susceptibility at **fixed density** from the continuum two-body amplitudes. In the units where a field $h$ couples to $M=N_\uparrow-N_\downarrow$ and $k_B=1$, the result in the high-temperature virial expansion is

$$
\frac{\chi_{\rm sph}-\chi_{\rm full}}{\beta n}
=0.2077228040\ldots\, n\lambda_T^3
+O((n\lambda_T^3)^2),\qquad
\lambda_T=\sqrt{2\pi\hbar^2\beta/m}.
\tag{1}
$$

The positive sign follows from the change of activity at fixed density. The mixed pair by itself contributes **zero** to the direct field curvature at fixed activity. I also give an exact retuned covariance comparison that works at fixed total particle number even near the transition, but do not evaluate its two limiting extrapolations there.

## 1. A surviving pair term

Use the continuum two-body input in [Jensen, Gilbreth and Alhassid, spherical cutoff discussion](https://arxiv.org/pdf/2408.16676). At infinite rest scattering length the relative s-wave amplitude is $f^{-1}=K/(2\pi)-ik$ for the sharp laboratory sphere, with total wave number $K$ and relative wave number $k$. For the full Brillouin-zone model the surviving term is just $-ik$. The spherical term can be understood from a high-momentum shell. At angle $\theta$ to the pair momentum the two simultaneous spherical restrictions shorten the relative radial interval by $K|\cos\theta|/2+O(K^2/\Lambda)$. Its angular mean is $K/4$. The linearly divergent radial integral carries factor $2/\pi$ in inverse-amplitude units, giving $K/(2\pi)$. This concerns the continuum limit at fixed momenta.

Put $d=\beta\hbar^2/m$, $s=K/(2\pi)$. For $s>0$ there is no bound state and the phase shift is $\delta(k)=\arctan(k/s)$. The excess relative pair trace is

$$
D(K)=\frac1\pi\int_0^\infty e^{-dk^2}\frac{s}{k^2+s^2}\,dk
=\frac12\operatorname{erfcx}(s\sqrt d).
$$

The first equality follows by counting large-radius radial levels $kR+\delta(k)=j\pi$ and subtracting the free density. The second follows by a Laplace integral for the denominator. The full model has $D=1/2$, including the threshold half-state, obtained continuously as $s\downarrow0$ or by the half-level shift of the radial spectrum.

Integrate over the center-of-mass Boltzmann factor $e^{-dK^2/4}$. With $x=K\sqrt d/2$, $\alpha=1/\pi$, the spherical trace divided by the full interaction trace is

$$
F=\frac4{\sqrt\pi}\int_0^\infty x^2e^{-x^2}\operatorname{erfcx}(\alpha x)\,dx
=\frac2\pi\left[\frac{\arccos\alpha}{(1-\alpha^2)^{3/2}}-\frac{\alpha}{1-\alpha^2}\right]
=0.7062355933\ldots .
\tag{2}
$$

For the evaluation integrate $e^{-u x^2}\operatorname{erfcx}(\alpha x)$ first. Writing the complementary error function as a Gaussian integral and measuring the resulting planar wedge gives $\arccos(\alpha/\sqrt u)/\sqrt{\pi(u-\alpha^2)}$ for $u>\alpha^2$. Differentiate in $u$ at one with a minus sign.

In volume $V$ the center-of-mass state count per thermal volume is $2^{3/2}V/\lambda_T^3$. Thus the change of the one-up, one-down partition function from free is $\sqrt2 F V/\lambda_T^3$ in the bulk pair coefficient, with $F=1$ for full. This calculation isolates the continuum scattering contribution and uses no many-body equation of state.

## 2. Why the density constraint matters

Use the spin-resolved cluster convention of [Liu and Hu](https://arxiv.org/abs/1008.1457). Write $z_\pm=z e^{\pm\beta h}$, $b_2^0=-2^{-5/2}$ and $B=F/\sqrt2$. Through second order the dimensionless pressure is

$$
\beta P\lambda_T^3=z_++z_-+b_2^0(z_+^2+z_-^2)+2B z_+ z_-+O(z^3).
$$

At zero field, the density and field derivatives give

$$
n\lambda_T^3=2z+4(b_2^0+B)z^2+O(z^3),\qquad
\chi\lambda_T^3/\beta=2z+8b_2^0z^2+O(z^3).
$$

The linear change of chemical potential with $h$ at fixed density vanishes at zero by spin symmetry. The two regulators nevertheless require different zero-field chemical potentials. Eliminating $z$ gives $\chi/(\beta n)=1+(b_2^0-B)n\lambda_T^3+O((n\lambda_T^3)^2)$, which proves (1) with coefficient $(1-F)/\sqrt2$. In units $\chi_0=3n/(2E_F)$ this gives $0.2083467419\ldots(T_F/T)^{5/2}$ for the leading difference. The orders here refer to the virial series. I do not assume an error bound for its truncation at transition temperatures.

A canonical combinatorial check keeps the total count $N$ fixed. In the classical zero-field ensemble $M$ is a sum of $N$ independent signs, and there are $(N^2-M^2)/4$ unlike pairs. The mixed pair insertion per pair is $\sqrt2 F\lambda_T^3/V$. Since $\operatorname{Var}(M^2)=2N(N-1)$, the first interaction correction to $\langle M^2\rangle/N$ is $-(1-1/N)F n\lambda_T^3/\sqrt2$. Like-spin exchange terms cancel in the regulator difference. This is the finite-count multiplicity of the bulk pair coefficient and does not include finite-box changes to the scattering spectrum.

## 3. Exact finite-lattice comparison at arbitrary temperature

Here is a way to obtain the required difference from a single interpolating family, keeping the order of limits explicit. Fix the finite lattice and particle number, and let $D$ count particles in the corners of the zone outside the retained sphere. Add a penalty $sD$, $s\ge0$, to the full kinetic energy. Write the interaction as $g_s C$ with $C$ the normalized contact operator and use the same rest-pair tuning convention at each point. In continuum-volume normalization this is

$$
\frac1{g_s}=-\int_{\rm BZ}\frac{d^3k}{(2\pi)^3}
\frac1{2(\epsilon_k+s\,{\bf1}_{\rm corner}(k))},
\qquad
g_s'=-g_s^2\int_{\rm corner}\frac{d^3k}{(2\pi)^3}
\frac1{2(\epsilon_k+s)^2}.
$$

Here $s$ is an energy independent of the earlier scattering variable. The zero-field fixed-$N$ trace includes all magnetizations. With $H_s=H_{\rm kin}+sD+g_s C$ one has exactly

$$
\chi_{\rm sph}^{(N)}-\chi_{\rm full}^{(N)}
=-\frac{\beta^2}{V}\int_0^\infty
\operatorname{Cov}_{s,N}(M^2,D+g_s'C)\,ds .
\tag{3}
$$

Use $\chi^{(N)}=\beta\langle M^2\rangle/V$, differentiate the Gibbs trace, and cyclically move the exponential past $M^2$, which commutes with every $H_s$. Thus ordinary covariance suffices even without commutation of the contact and kinetic penalty. At fixed finite lattice the low eigenvalues and their spectral groups approach those of the compression to $D=0$ as $s\to\infty$. This follows by a block Schur complement with complementary inverse $O(1/s)$, since $g_s$ has a finite limit. The other weights vanish exponentially. The compressed Hamiltonian is precisely the spherical projection with the retuned coupling, proving (3) as an improper endpoint integral.

Equivalently in each magnetization sector $q$ define $A_q(s)=\langle D+g_s'C\rangle_{s,N,M=q}$. For even $N$, relative to the zero sector the partition ratios at the spherical endpoint are their full-zone values times

$$
\exp\left[-\beta\int_0^\infty (A_q(s)-A_0(s))\,ds\right]
$$

for sectors with surviving states. The formula with a surviving reference sector works for odd counts as well. Thus only sector differences of the kinetic and retuning derivatives matter. Dropping the retuning contribution changes the comparison. One must take the filling limit of (3) for each $N$ before the $N\to\infty$ limit. Moving either limit inside the integral is an additional hypothesis.

## 4. Checks and open part

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. It compares the Gaussian phase-shift integral and the center-of-mass integral with their closed forms, checks the exact spin multiplicities up to 200 particles, and tests the path identity on a small noncommuting rank-one toy Hamiltonian. The toy example checks the derivative and its sign convention only. Determining (3) in the two many-body limits near the transition still requires data or bounds on those correlations.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
