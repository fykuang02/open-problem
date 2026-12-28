# PC-13926 · Testing staggered pair coherence with charge and spin spectra

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013926/) · Partial theory · [Research record](log.md) · [Checks](check.py) · [Output](check_output.txt)

A narrow density line at momentum $\pi$ can also come from slowly moving alternating charges. I give two tests for a pumped, open Hubbard chain. First, a finite-duration charge spectrum and equal-time spin and charge correlations determine the **sign and size of nearest-neighbor pair transfer**, without assuming stationarity. Second, sufficiently strong data certify a **lower bound on low-frequency pair removal within a specified momentum interval around $\pi$**. This uses a positive local operator controlling the cost of imperfect staggered alignment, including intervening singly occupied sites.

The first test succeeds in a small pulse calculation. The stronger test is illustrated on a separate benchmark. Neither constitutes an observation in a solid. Both require an absolute calibration of the underlying observables. An unprocessed resonant inelastic X-ray scattering (RIXS) intensity is insufficient.

## 1. The measured combination

Use units $\hbar=a=1$ with lattice spacing $a$. During the probe let

$$
 H=-t_h\sum_{j=1}^{L-1}\sum_\sigma(c_{j\sigma}^\dagger c_{j+1,\sigma}+\mathrm{h.c.})
   +U\sum_j(n_{j\uparrow}-1/2)(n_{j\downarrow}-1/2),\qquad t_h>0.
$$

Allow any post-pump state at half filling. Let $z_j=n_j-1$, $A_j=z_j^2$, $\Delta_j=c_{j\downarrow}c_{j\uparrow}$, and $\mathbf S_j=c_j^\dagger\boldsymbol\sigma c_j/2$. Use the same probe time and gate for all channels. A bar denotes the average of an expectation with weight $g^2$ for the real unit-norm amplitude

$$
 g(s)=T^{-1/2}\cos(\nu s)\ \text{on }[-T,T],\qquad
 \nu=\pi/(2T),
$$

zero elsewhere, with $s$ measured from the delay. Define the positive, unsymmetrized spectrum and moments

$$
 O_q=\sum_{j=1}^L e^{-iqj} O_j,\qquad
 I_O(q,\omega)=\frac{1}{2\pi L}
 \left\langle\left|\int ds\,g(s)e^{i\omega s}O_q(s)\right|^2\right\rangle,\qquad
 M_{p,O}(q)=\int_{\mathbb R}d\omega\,\omega^p I_O(q,\omega).
$$

Here $|X|^2=X^\dagger X$. Include both signs of energy transfer and the full equal-time intensity. Write $\int_q=\int_{-\pi}^{\pi}dq/(2\pi)$ and set

$$
 Z_r=\int_q\cos(rq) M_{0,z}(q)=\frac{1}{L}\sum_{j=1}^{L-r}\overline{z_j z_{j+r}},
 \qquad
 S_1=\frac1L\sum_j\overline{\mathbf S_j\cdot\mathbf S_{j+1}} .
$$

Obtain $S_1$ by summing the three analogous spin moments, or multiplying one by three in a spin-rotation-invariant state. Sums include only existing sites or bonds. The mean double occupancy is $d=Z_0/2$ at half filling. The test is

$$
 \boxed{\quad
 K=\int_q\frac{M_{2,z}(q)-\nu^2 M_{0,z}(q)}
                    {4t_h^2\sin^2(q/2)},\qquad
 R=-\frac1L\sum_j\mathrm{Re}\,\overline{\Delta_j^\dagger\Delta_{j+1}}
  =\frac{K-(1-1/L)+Z_1+4S_1}{4}.
 \quad} \tag{1}
$$

A positive $R$ rejects local charge dephasing, even allowing arbitrary spin correlations and spatially correlated occupation probabilities. It measures the first staggered harmonic. It cannot alone establish a peak at exactly $\pi$ or even exclude independent short dimers. Compare pumped and unpumped estimates. A pump-induced increase in $d$ alone makes no contribution to $R$ under the dephased null.

**Derivation.** Plancherel applied to the derivative of $g O_q$ gives a cross term $gg'\partial_s\langle O_q^\dagger O_q\rangle$. Integrating by parts, the terms without $\dot O_q^\dagger\dot O_q$ reduce to $-gg''\langle O_q^\dagger O_q\rangle$. The endpoint term vanishes, so

$$
 M_{2,O}-\nu^2 M_{0,O}=L^{-1}\overline{\dot O_q^\dagger\dot O_q}\ge 0. \tag{2}
$$

This corrects the broadening even for a nonstationary state. For a Gaussian with $g^2$ of variance $\sigma^2$ replace the left side by $M_{2,O}+(\partial_{\rm delay}^2-\sigma^{-2})M_{0,O}/4$ if scanning the same dynamics. This follows by writing $gg''$ in terms of the delay derivatives of $g^2$.

Let $X_j=\sum_\sigma c_{j\sigma}^\dagger c_{j+1,\sigma}$ and $J_j=it_h(X_j-X_j^\dagger)$. Then $\dot z_j=J_j-J_{j-1}$ with no exterior currents. The Fourier transform gives the factor $1-e^{-iq}$. Thus the integrand of $K$ has a removable singularity and Parseval gives $K=\sum_j\overline{J_j^2}/(Lt_h^2)$. Fermion anticommutation gives $X_j^2=2\Delta_j^\dagger\Delta_{j+1}$ and

$$
 J_j^2/t_h^2=1-z_jz_{j+1}-4\mathbf S_j\cdot\mathbf S_{j+1}
 -2(\Delta_j^\dagger\Delta_{j+1}+\mathrm{h.c.}),
$$

proving (1). All charge and spin integrals here, including $Z_r$ up to $r=\ell-1$, are exact on a shifted uniform grid $q_k=(2k+1)\pi/M$ modulo $2\pi$ with $M\ge L+\ell$ by the degrees of the Fourier polynomials. For (1) alone $M=L+1$ suffices.

**Missing data and perturbations.** For a lower bound on $K$, omit inaccessible momenta and at retained $q$ replace the numerator by

$$
 \left[\int_{\rm measured} \omega^2 I_z(q,\omega)\,d\omega
       -\nu^2 M_{0,z}^{\rm upper}(q)\right]_+.
$$

Use lower confidence bounds on the measured integral and upper bounds on the full zeroth moment. Subtract any known detector broadening first. Missing high energies can make the test inconclusive. Use simultaneous lower bounds for $Z_1,S_1$ in (1). This permits discarding unstable small-$q$ data. In the exact $K$ comparison, if a correction to $\dot z_q$ has root mean square norm at most $\epsilon$ in the measured region with the same Fourier weight $1/(4Lt_h^2\sin^2(q/2))$ and gate, use $[\sqrt{K_{\rm lower}}-\epsilon]_+^2$ for the nearest-neighbor current by the triangle inequality. Density interactions commute with $z_j$ and leave (1) intact. Hopping beyond nearest neighbors or residual Peierls phases need independent control.

## 2. From local data to a finite momentum interval

Use the pseudospins $\eta_j^+=(-1)^j\Delta_j^\dagger$, $\eta_j^-=(\eta_j^+)^\dagger$, $\eta_j^z=z_j/2$. They have spin $1/2$ when $A_j=1$ and spin zero otherwise. Define

$$
 D_{ij}=(A_i+A_j)/8-\boldsymbol\eta_i\cdot\boldsymbol\eta_j,\qquad
 \delta=L^{-1}\sum_j\overline{D_{j,j+1}} .
$$

$D_{ij}$ equals the pseudospin singlet projector when both sites are active ($A=1$), $1/8$ for exactly one active site, and zero for neither. In particular $\delta\ge0$. Let $a_r=L^{-1}\sum_{j=1}^{L-r}\overline{A_j+A_{j+r}}$. It lies between $2Z_0-2r/L$ and $2Z_0$, so no endpoint measurement is essential. Equation (1) gives $\delta=a_1/8-Z_1/4-R$.

**Propagation inequality.** For $r\ge1$ set $c_1=1$ and $c_r=\max(4,r)$ for $r\ge2$. Then

$$
 D_{i,i+r}\ \le\ c_r\sum_{j=i}^{i+r-1}D_{j,j+1}. \tag{3}
$$

All $A_j$ commute with these operators. Fix their pattern. If one end alone is active there is at least one mismatch. If both ends are active with an inactive interior site, two mismatches cost at least $1/4$, and the left side is bounded by one. If all are active, use the path version of a transposition comparison, related to the [interchange-process inequality](https://arxiv.org/abs/0906.1238). For three active sites and $u,v>0$,

$$
 D_{13}/(u+v)\le D_{12}/u+D_{23}/v .
$$

Indeed in the subspace with one up pseudospin the form of $D_{ij}$ on amplitudes $x$ equals $|x_i-x_j|^2/2$. Weighted Cauchy proves the assertion, and flipping all three spins covers the one-down subspace. Both remaining sectors vanish. Iterate with $u$ the preceding path length and $v=1$. This also proves (3) on states with coherent superpositions of active sets.

Define the momentum weight $F_\ell(k)=\ell^{-1}|\sum_{j=0}^{\ell-1}e^{ijk}|^2$ for $2\le\ell\le L$. It is nonnegative and integrates to one. Summing (3) over all pairs at distance $r$ counts each bond at most $r$ times. Hence

$$
 \begin{aligned}
 P_\ell&=\int_q F_\ell(q-\pi)M_{0,\Delta}(q)\\
 &\ge d+2\sum_{r=1}^{\ell-1}(1-r/\ell)
 \left(\frac{a_r}{8}-\frac{Z_r}{4}-r c_r\delta\right)=:P_* .
 \end{aligned}\tag{4}
$$

This uses $\mathrm{Re}\,\eta_i^+\eta_j^-$ in the sense of its Hermitian part. For data, take an upper bound for $\delta$ and lower bounds on the other combined terms. The penalty grows as $\ell^3\delta$, so this works best for strongly aligned states at a finite length.

## 3. A low-frequency test

The spectrum in the next bound is a positive **pair-removal correlation**. It is different from a retarded susceptibility. At exact half filling the commutator of the conserved total raising and lowering operators has zero mean, even when equal-time pair intensity is large. In the stated Hamiltonian the pair frequency is referenced to the particle-hole-symmetric chemical potential.

Let $B_j=c_{j\downarrow}c_{j+1,\uparrow}+c_{j+1,\downarrow}c_{j\uparrow}$ and $b=L^{-1}\sum_j\overline{B_j^\dagger B_j}$. Direct commutation gives

$$
 i\dot\Delta_j=-t_h(B_{j-1}+B_j),\qquad
 B_j^\dagger B_j=n_jn_{j+1}/2-2\mathbf S_j\cdot\mathbf S_{j+1}.
$$

The centered on-site interaction gives zero because empty and double occupation have equal interaction energy. Thus $b\le(1+1/L+Z_1)/2-2S_1$ by half filling and the endpoint bound $|z|\le1$. Since $F_\ell(q-\pi)|1+e^{-iq}|^2\le4/\ell$, (2) and the second-moment tail inequality yield, for $\Omega>\nu$,

$$
 \int_q F_\ell(q-\pi)\int_{-\Omega}^{\Omega} I_\Delta(q,\omega)\,d\omega
 \ \ge\ (1-\nu^2/\Omega^2)P_*-\frac{4t_h^2 b}{\ell\Omega^2}
 =:G_* . \tag{5}
$$

If extra terms in $\dot\Delta_q$ have weighted root mean square at most $\epsilon_\Delta$ using $F_\ell(q-\pi)/L$ and the same gate, replace $4t_h^2 b/\ell$ by $(2t_h\sqrt{b/\ell}+\epsilon_\Delta)^2$. This matters for intersite interactions that passed the charge test unchanged.

For a circular interval $|q-\pi|\le Q$, $0<Q<\pi$, denote by $W$ the integral of $I_\Delta$ over that interval and $|\omega|\le\Omega$ with measures $dq/(2\pi)$ and $d\omega$. Since $F_\ell\le\ell$, its supremum outside is at most $1/[\ell\sin^2(Q/2)]$, and the total integrated pair intensity is $d$, we have

$$
 \boxed{\quad W\ge \frac{G_*-d/[\ell\sin^2(Q/2)]}{\ell}.\quad} \tag{6}
$$

Under the null that all gate-averaged off-site transfers vanish, $M_{0,\Delta}(q)=d$ identically, hence $W\le dQ/\pi$ regardless of carrier dynamics. A lower bound exceeding this threshold therefore certifies excess low-energy intensity in the desired momentum region. It does not require a direct pair detector, provided the Hamiltonian and charge and spin calibration are trusted. A direct pair-sensitive measurement could instead test the prediction independently.

## 4. Two different numerical tests

**A pumped chain.** [Ejima and Fehske, Fig. 1 and Eqs. (2)–(3)](https://arxiv.org/pdf/2301.04496) already find staggered enhancement beyond double occupancy in an infinite chain. In hopping units I use their $U=8$ and hopping phase $0.4\exp[-(s-10)^2/8]\cos[7(s-10)]$ on $0\le s<20$, switching it off at 20. I use a different, small open chain of six sites with three electrons of each spin, initially in its ground state. The cosine probe spans times 20 to 24.

The [standard-library calculation](check.py) uses shifted power iteration, then fourth-order Runge–Kutta evolution. Independently of the transfer matrix elements, it calculates the corrected charge moment via $\|[H,z_q]\psi\|^2/L$ at seven shifted momenta and computes $S_1$ by spin symmetry. The direct and reconstructed $R$ agree within $2\times10^{-11}$ on the normalized numerical states. This checks the operator relation, not a noisy inversion of experimental data.

| State or time step | $d$ | $K$ | $R$ | $M_{0,\Delta}(\pi)$ |
| --- | ---: | ---: | ---: | ---: |
| Equilibrium | 0.03293 | 2.31953 | −0.01584 | 0 |
| Pump, 0.02 | 0.20879 | 1.64641 | 0.03695 | 0.50157 |
| Pump, 0.01 | 0.20882 | 1.64633 | 0.03696 | 0.50163 |

The raw current variance **decreases** even as staggered transfer turns positive. A one-sided combined uncertainty smaller than $4R\simeq0.148$ in $K+Z_1+4S_1$ would preserve this sign in the model. The finer step has final squared-norm drift about $-3.1\times10^{-5}$. Step comparison is only a convergence check.

At $q=\pi$ the commutator vanishes exactly, so $I_\Delta(\pi,\omega)=|\int ds\,g(s)e^{i\omega s}|^2 M_{0,\Delta}(\pi)/(2\pi)$. In this calculation the line area at the finer step is about $2.40d$. This is a direct state-vector prediction. Its linewidth alone would say nothing about the weight. I do not infer a bulk peak from these six sites.


**A finite-band prediction for the pulse.** With a direct measurement or calculation of $M_{0,\Delta}(\pi)$ one can use a second, short-chain bound even for $\Omega<\nu$. Conditional on $M_{0,\Delta}(\pi)\ge0.5015$ and $d\le0.2089$ as suggested by both runs, choose $\Omega=0.5$, $Q=0.15$ radians. Then

$$
 \frac{\pi W}{Q}\ \ge\ 0.22749\ >\ 0.2089 .
$$

This bound uses the separately calculated central pair weight, beyond the information in (1). To derive it, write $\beta=T^2-2/\nu^2$. Since the gate is even and nonnegative, $\cos(\omega s)\ge1-\omega^2s^2/2$ gives $\widehat g(\omega)\ge \widehat g(0)(1-\beta\omega^2/2)$ with $\widehat g(0)=2/(\nu\sqrt T)$. The right side stays positive on the band. The in-band fraction of the central line therefore exceeds

$$
 f_0=\frac{4\Omega}{\pi\nu^2 T}
 \left(1-\frac{\beta\Omega^2}{3}+\frac{\beta^2\Omega^4}{20}\right)=0.48436\ldots .
$$

Write the in-band intensity at $\pi+k$ as $\|\sum_j e^{-ikx_j}v_j\|^2$ with $x_j=j-(L+1)/2$. The vectors are the gated Fourier transforms of $(-1)^j\Delta_j$ acting on a purification of the state, restricted to the band and divided by $\sqrt{2\pi L}$. Plancherel gives $\sum_j\|v_j\|^2\le d$. Averaging intensities at $\pm k$ retains at least the squared norm of the cosine sum. By Cauchy and $|1-\cos(kx_j)|\le k^2x_j^2/2$, this is bounded below by $[X-Y k^2]_+^2$ with

$$
 X=\sqrt{0.5015 f_0},\qquad Y=\frac12\sqrt{0.2089\sum_j x_j^4}.
$$

Here $X>YQ^2$. Integrating gives $\pi W/Q\ge X^2-2XYQ^2/3+Y^2Q^4/5$. The interval shrinks quickly with system size at fixed central weight. The test is a finite-resolution correlation bound, with no claim to resolve an intrinsic linewidth.

**Sensitivity of the stronger, finite-band test.** As a separate check take $L=1000$ and a normalized state proportional to $(\sum_j\eta_j^+)^{L/2}|0\rangle$. No preparation of this state by the preceding pulse is assumed. Uniform sampling of configurations with $L/2$ occupied pairs gives $A_j=1$, $d=1/2$, $\overline{z_i z_j}=-1/(L-1)$ for distinct sites, and $\mathrm{Re}\,\overline{\eta_i^+\eta_j^-}=L/[4(L-1)]$ by counting configurations with a movable pair. Thus $\delta=0$, $b=(L-2)/(2L)$ and $P_{12}=3.240824$.

Choose $\ell=12$, $Q=\pi/6$, $\nu=0.05t_h$, $\Omega=0.5t_h$. The [computed bound](check_output.txt) is $W\ge0.16008$ after rounding down, while the incoherent ceiling is $1/12\simeq0.08333$. Even allowing an upper bound $\delta\le0.002$ with the other inputs exact gives $W\ge0.11105$. The sensitivity coefficient multiplying $\delta$ in (4) is $297.17$ to two decimals. This stringent threshold illustrates why partial local alignment may pass (1) while (6) remains inconclusive.

## 5. What a solid-state experiment would have to supply

[Mitrano et al., p. 12](https://markdean.info/assets/pdf/mitrano2024exploring.pdf) propose looking for collective signatures in time-resolved RIXS. Prior work includes [optical excitation in the Hubbard model](https://arxiv.org/abs/1809.01865), [phonon-assisted changes in stability](https://arxiv.org/abs/2412.19205), [nonlinear optical signatures](https://arxiv.org/abs/2409.04604), and steady-state calculations of [pairing](https://arxiv.org/abs/2602.17238) and [particle-hole asymmetry](https://arxiv.org/abs/2606.05092). The proposed increment here is the charge-moment reconstruction and its quantitative propagation to a pair spectral interval.

For a chain such as Sr₂CuO₃, separate the spin and density channels and determine their absolute normalizations, probe envelopes and energy responses on the same delay series. Validate the effective single-band operators and bound nonlocal matrix elements, chain leakage, orbital backgrounds and further hopping. Use an unpumped control and a reference with comparable double occupancy. For any claimed signal report the lower bound and its full uncertainty against the specified null. A [cuprate-chain spin-channel measurement](https://arxiv.org/abs/2609.08134) is relevant to one ingredient. Neither that result nor [two-electron emission from an optimally doped superconductor](https://arxiv.org/abs/2611.09857) establishes a calibrated on-site pair spectrum in a pumped Mott insulator. [Coincidence photoemission theory](https://arxiv.org/abs/2606.18616) also distinguishes different emission protocols.

Equation (1) requires broadband information. An isolated quasielastic RIXS feature cannot substitute for it. Neither test rules out all short-range coherent alternatives or proves a divergent susceptibility, phase stiffness or superconductivity. New measurements and a material-specific calibration remain essential.
