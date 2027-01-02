# A sharp collision-rate budget for reversing the single-particle anisotropy while preserving the ADMR curves

[Hussey](https://arxiv.org/pdf/0804.2984) juxtaposes several damping probes. [Prestel et al.](https://arxiv.org/pdf/1009.0213) compare Raman with single-particle spectra and discuss the abrupt change near $p=0.21$. [Ayres et al.](https://arxiv.org/pdf/2012.01208), in their supplementary discussion of alternative transport simulations, consider an inverted low-temperature rate and the constraint from the velocity anisotropy. Here I hold the velocities **fixed** and instead change the in-scattering vertex. I ask how large a single-particle linewidth is necessary to reconcile all three responses in one reversible quasielastic model.

## Which response is being fitted?

Use a cylindrical Fermi surface with angle $\phi$ (zero at an antinode) and interlayer phase $\chi$ modulo $2\pi$. Use uniform angular measure and a symmetric nonnegative transition measure $W$ per initial state. Symmetry means detailed balance against the uniform measure. Assume invariance under a common shift of $\chi$ and the tetragonal symmetries. At a fixed temperature, the positive linearized collision operator is
$$
 K f=\int [f(\phi,\chi)-f(\phi',\chi')]W_\phi(d\phi',d(\chi'-\chi)).
$$
The **out-rate** $A(\phi)=\int W_\phi$ is the inverse single-particle lifetime, with self-transitions omitted. In the simple quasielastic spectral convention it equals twice the energy half-width divided by $\hbar$. Matrix elements, dispersion renormalization and resolution must be removed before making this identification.

The following three sector conditions specify a strong version of a common relaxation-time fit.

1. On every $\chi$-independent function odd under $\phi\mapsto\phi+\pi$, $K$ acts by multiplication by $C(\phi)>0$.
2. On $f=e^{i\chi}h(\phi)$ for **every** angular profile $h$, $K$ acts by the same $C(\phi)$.
3. On the two Raman vertices $\cos 2\phi,\sin 2\phi$, $K$ has eigenvalues $\gamma_1,\gamma_2>0$.

All rates are bounded, with the specified angular rates even and $\pi/2$ periodic. The normalized relaxational Raman loss in channel $i$ is $\gamma_i\omega/(\gamma_i^2+\omega^2)$, from the real part of $\omega(K-i\omega)^{-1}$ in its normalized vertex. This concerns the low-frequency quasiparticle sector. The full optical spectra can contain other contributions.

The first two conditions retain more information than a single transport relaxation time. In leading order in the interlayer warping, tilted-field streaming has the form $\Omega(\partial_\phi+a(\phi)\partial_\chi)$ for real $a$. The first sector is invariant and contains the in-plane currents. The second and its conjugate are invariant and contain the interlayer current $t(\phi)\sin\chi$. The linear response equation is $(K+\text{streaming})f=v$. Thus every angle-dependent magnetoresistance (ADMR) trace in this approximation is identical to that computed with the multiplicative transport rate $C$, including its in-scattering interpretation through $K$. Mixed current terms vanish by Fourier orthogonality. The same conclusion holds with an imaginary frequency shift for ac response. These sector equalities are assumptions about a class of kernels, stronger than agreement with finitely many experimental points.

## Necessity and sharpness at Raman collapse

When $\gamma_1=\gamma_2=\gamma$, the following inequalities are necessary and, with strict slack, sufficient:
$$
 \boxed{\quad C(\phi)\ \ge\ \gamma/2,\qquad
 A(\phi)\ \ge\ [3C(\phi)+\gamma/2]/4.\quad}
 \tag{1}
$$
The bound is pointwise almost everywhere. Both constants are sharp in the closure. Arbitrarily large nodal out-rates are compatible with unchanged transport. Small absolute rates at the antinode can rule the model out.

**Necessity.** Let $r$ be the rate to angles outside the initial and antipodal rays, $b$ the rate to the antipodal ray, and $q$ the rate at unchanged angle with changed $\chi$. Thus $A=r+b+q$. For each initial angle, the odd-sector identity fixes the difference of the angular gain measure and its $\pi$ translate, by testing all odd harmonics. Off the two rays the angular measure is therefore antipodally balanced. Comparing its atoms on the two rays gives $C=r+2b$. Likewise the first $\chi$ harmonic identity forces the gain measure weighted by $e^{i(\chi'-\chi)}$ to vanish off the initial ray. If $\rho$ is the average cosine of the shift at unchanged angle (arbitrary in $[-1,1]$ when $q=0$), then
$$
 C=r+b+q(1-\rho),\qquad b=q(1-\rho)\le 2q.
$$
These identities use only measures, so they apply to singular scattering. The equalities may be tested first on a countable Fourier basis to use a common set of full measure.

Both unchanged and opposite angles preserve the Raman vector $v=(\cos2\phi,\sin2\phi)$. Consequently the mean outgoing vector off those rays, multiplied by $r$, is $rv-\operatorname{diag}(\gamma_1,\gamma_2)v$. Its length is at most $r$, so in general
$$
 r\ge r_*(\phi)=
 \frac{\gamma_1^2\cos^2 2\phi+\gamma_2^2\sin^2 2\phi}
 {2(\gamma_1\cos^2 2\phi+\gamma_2\sin^2 2\phi)}.
$$
It follows that $C\ge r_*$ and $A\ge r+3b/2=(3C+r)/4\ge(3C+r_*)/4$. Equal Raman rates give (1).

**Construction.** More generally let $r=(\max_i\gamma_i+\eta)/2$ with $0<\eta<\min_i\gamma_i$. Suppose $C>r$ and $4A>3C+r$ uniformly. In the equal case any uniform strict margins in (1) permit such an $\eta$. For strict a.e. margins without uniform slack one can set $\eta=0$, losing the uniform mixing guaranteed by the reset. Use these independent scattering channels, each with a fresh uniform outgoing $\chi$ except the last:

- Rate $\eta$: reset both angles uniformly.
- Rate $(\min_i\gamma_i-\eta)/2$: send $\phi$ to $\phi\pm\pi/2$ with equal probabilities. This flips both Raman components.
- Rate $(\gamma_1-\min_i\gamma_i)/2$: send $\phi$ to $\pi/2-\phi$ or its antipode equiprobably. This flips only the first component.
- Rate $(\gamma_2-\min_i\gamma_i)/2$: send $\phi$ to $-\phi$ or its antipode equiprobably. This flips only the second component.
- Rate $b=(C-r)/2$: send $\phi$ to $\phi+\pi$.
- Rate $q=A-r-b$: keep $\phi$ and change $\chi$ by a symmetric increment with first cosine moment $\rho=1-b/q$. Since $q>b/2>0$, one choice is the circle Poisson density
$$
 \frac{1-\rho^2}{2\pi(1-2\rho\cos u+\rho^2)} .
$$

The first four rates sum to $r$. The paired angle maps are either involutions or occur with their inverses. The last two rates are unchanged on reversal. Thus detailed balance, positivity and number conservation are explicit. Opposite outgoing directions cancel odd gain from the first four terms. Uniform phase kills their first interlayer harmonic, and that of the backscatterer. The last term leaves all in-plane and Raman functions unchanged. Adding losses and gains gives precisely the three sector conditions and out-rate $A$. This proves sufficiency. Increasing $C$ and $A$ by the same arbitrarily small constant moves any pair satisfying (1) into its strict interior. This is a statement about the closure, without counting exact null collisions as linewidth.

The singular angular choices are useful for an exact theorem. They also admit a regular approximation. Convolve the symmetric joint transition measure in its incoming and outgoing in-plane angles independently with an even smooth kernel supported in $[-\epsilon,\epsilon]$. The uniform reset is unchanged. With $P$ denoting this averaging and $G$ the old gain operator, the new collision operator is multiplication by $PA$ minus $PGP$. For smooth rate profiles with uniform strict margins, its difference from $K$ on each fixed smooth test function is $O(\epsilon^2)$ in norm by centered Taylor expansion. For the static orbit solution in either current sector, smoothness follows from the scalar first-order equation with positive real damping (or direct division at zero streaming). The inverse of the perturbed operator plus streaming on mean-zero sources has norm at most $1/\eta$ by positivity and skew-adjointness. The resolvent identity thus gives an $O(\epsilon^2)$ response change at each fixed field and angle. The analogous Raman statement follows on the old eigenfunctions. Exact agreement requires the idealization, whereas approximate agreement does not require strictly zero angular width.

## Application to a Tl2201 transport parameterization

Use the central **40 K** fits of [Abdel-Jawad et al., Table I and Eq. (1)](https://arxiv.org/pdf/0708.2086), adopting their constant cyclotron frequency convention $\beta=0$. In units of $1/\tau_0$ let $C=1+\alpha\cos4\phi$. For illustration take equal normalized Raman widths $\gamma=1$ and the **hypothetical** inverted out-rate $A=g(1+3\sin^2 2\phi)$. The factor four is motivated by the low-temperature discussion in [Ayres et al., supplementary pp. 15–16](https://arxiv.org/pdf/2012.01208). It is not a matched-temperature measurement. The limiting $g$ is fixed by the antinode alone, $g_{\min}=(3(1+\alpha)+1/2)/4$, provided $1-\alpha\ge1/2$.

| Crystal $T_c$ (K) | $\alpha$ | $g_{\min}$ |
|---:|---:|---:|
|15|0.31|1.1075|
|15|0.32|1.1150|
|17|0.29|1.0925|
|20|0.36|1.1450|
|32|0.42|1.1900|
|35|0.45|1.2125|

Thus $g=1.25,\eta=0.04$ works for all six central parameter sets. With $g=1$, the same factor-four reversal would fail for all six. At fixed $g=1.25$ one may continuously lower either Raman width while keeping the larger at unity and both above $\eta$, without changing either the ARPES or transport prediction. A sudden change in the Raman contrast therefore need not set the doping at which the other contrasts vanish. This construction does not predict the location of that change.

For a numerical orbit example use the first row's warping ratios $t=\sin2\phi+0.73\sin6\phi-0.27\sin10\phi$, dropping the small in-plane radius modulation. Set $\Omega\tau_0=0.20$ and $a=\kappa\sin(\phi-\psi)$. For $\kappa=5$ relative to zero tilt at the **same perpendicular field**, the computed interlayer resistivity ratios at $\psi=0,\pi/8,\pi/4$ are $1.29268,1.23595,1.18125$. The code solves the first harmonic orbit equation and checks the full angular collision identities separately. The ratios illustrate a field geometry, without a fit to raw curves. Higher interlayer harmonics can distinguish kernels: with the Poisson choice the second sees $A-q\rho^2$, generally different from $C$.

## Experimental limits

The sharp test requires absolute rates, calibrated band velocities and the same sample, temperature and doping. It addresses consistency within one quasielastic angular theory. The measured ADMR parameter combines scattering and velocity anisotropy. Energy dependence, superconducting fluctuations, Raman vertices beyond the two harmonics and the high-field in-plane anomalies discussed by Ayres et al. are outside the calculation. No unique microscopic mechanism or common doping curve across compounds has been determined.

## Research record

[PC-14232](https://openrsi.foundation/openrsi-physics/commons/p/PC-014232/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks detailed balance, positivity, constant mode, both Raman eigenvectors, the entire odd sector, the interlayer rate and six parameter sets. Compares two angular resolutions for tilted orbits.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
