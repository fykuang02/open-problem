# An exactly contractible switched-bond Hubbard emitter and an eight-site Fock benchmark

For [PC-4003](https://openrsi.foundation/openrsi-physics/commons/p/PC-004003/) I give an exactly solvable **switched-drive model** at the leading optical orders. Two modes share six electronic amplitudes. For three disjoint-bond layers on a dimer product state, their exact spatial contraction needs bond dimension at most 96 at any length. The local time integrals are evaluated numerically. The size sweep through 128 sites applies only to this finite-depth model.

Separately, I test the same source equations on the **always-on periodic eight-site chain** from [Lange et al., Sec. III C](https://arxiv.org/pdf/2512.14174), starting in its correlated ground state and retaining the whole ten-cycle pulse. A bidirectional two-mode Fock calculation gives an independent weak-coupling benchmark for the linear-current model. This small-system test makes no claim of uniform-in-size accuracy for the always-on drive. The broader question in [the attosecond roadmap](https://arxiv.org/abs/2604.15085) remains open.

## Why six wavefunctions suffice

Use the interaction picture of two initially empty detected modes of frequencies $\omega_1,\omega_2$, a driven electronic Hamiltonian $H(t)$, and a Hermitian electronic current $J(t)$. In units with $\hbar=1$ couple the field linearly by
$$
 g\sum_{r=1}^2 J(t)\left(e^{\mathrm i\omega_r t}a_r^\dagger+e^{-\mathrm i\omega_r t}a_r\right).
$$
Mode form factors can be included in each source. The following numbers refer to equal coupling and the linear current model. A quadratic light vertex, if present in a different Hamiltonian, must also enter the pair source.

In the ring of commuting polynomials in $z_1,z_2$ truncated after total degree two solve
$$
 \mathrm i\dot\Phi=\left(H(t)+\sum_{r} z_r e^{\mathrm i\omega_r t}J(t)\right)\Phi,
 \qquad \Phi(0)=|\psi_{\rm el}\rangle .
$$
Write $v_0,v_1,v_2,v_{11},v_{12},v_{22}$ for the final coefficients of $1,z_1,z_2,z_1^2,z_1z_2,z_2^2$. These are electronic vectors. For occupations $\alpha$ with $|\alpha|\le2$ the leading Fock amplitude is $g^{|\alpha|}\sqrt{\alpha!}\,[z^\alpha]\Phi$. At minimal order every vertex must create a photon. The next correction requires two more vertices. This keeps the ordered current products, including propagation between two emissions. Treating the two emissions as independent would generally give a different pair amplitude.

For fixed finite volume and duration the Dyson expansion about $g=0$ is controlled on the vacuum. The order-$d$ term in norm is bounded by $(4|g|\int\|J(t)\|\,dt)^d/\sqrt{d!}$. At vertex $l$ the accessible sector has at most $l-1$ input photons, and each ladder operator costs at most $\sqrt l$. Time ordering divides the product integral by $d!$. Polynomial photon moments cost only additional powers of the accessible photon count. This estimate is conservative and need not be small uniformly in length.

Define $a_r^{(1)}=\langle v_0,v_r\rangle$, $N_r=\|v_r\|^2$ and take quadratures normalized to vacuum variance $1/2$. The output coefficients are
$$
 \min_\theta \operatorname{Var}X_{r,\theta}
 =\tfrac12+g^2\left[N_r-|a_r^{(1)}|^2-
  |2\langle v_0,v_{rr}\rangle-(a_r^{(1)})^2|\right]+O(g^4),
$$
$$
 \langle a_1^\dagger a_2\rangle_c
 =g^2\left[\langle v_1,v_2\rangle-\overline{a_1^{(1)}}a_2^{(1)}\right]+O(g^4),\qquad
 \operatorname{Cov}(n_1,n_2)=g^4\left[\|v_{12}\|^2-N_1N_2\right]+O(g^6).
$$
Indeed only a state containing both modes contributes to $n_1n_2$. Vacuum normalization corrections do not enter the displayed orders. The sign of the quadrature coefficient tests weak-coupling squeezing.

This construction requires one initial electronic state. There is no sum over a complete basis of field-free eigenstates. For $m$ modes the corresponding polynomial has $\binom{m+2}2$ coefficients. This by itself saves a Hilbert-space factor but does not make a dense electronic vector scalable.

## Accuracy check available for a general drive

Stack the coefficient vectors in a direct sum with its Euclidean norm. Multiplication by a single variable is a partial shift of norm one. A propagator on this sum has norm at most
$$
 P_2(K)=1+K+K^2/2,\qquad K=\int\sum_r\|J_r(t)\|\,dt,
$$
where $J_r$ includes any mode factors. This follows by removing the common unitary electronic evolution. All source products of length three vanish. For a differentiable approximate trajectory $\widetilde\Phi$ with residual $R=\mathrm i\dot{\widetilde\Phi}-\mathcal H_{\rm poly}\widetilde\Phi$, the final vector error is bounded by
$$
 P_2(K)\left(\|\widetilde\Phi(0)-\Phi(0)\|+\int\|R(t)\|\,dt\right).
$$
Add jump norms inside the parentheses for discontinuous compression steps. An approximate Gram entry then differs by at most $\delta(\|\tilde v_a\|+\|\tilde v_b\|)+\delta^2$ when $\delta$ is the vector error bound. These bounds allow, for instance, a piecewise interpolated matrix product trajectory checked by local Hamiltonian applications and tensor contractions. A small discarded weight alone would not give this guarantee. The numerical table below reports convergence differences, not rigorous residual enclosures.

## Always-on periodic chain with eight sites

### Electronic and optical conventions

Use atomic units, $t_0=0.0191$, lattice spacing $a=7.5589$, $\omega_L=t_0/2$, $F_0=t_0/a$, $N_c=10$ and $g_0=3\times10^{-9}$ as in Sec. III C of [Lange et al.](https://arxiv.org/pdf/2512.14174). I use the stated relation for $F_0$ rather than its rounded decimal. With $\tau=t_0t$ and $B=\sum_{i,\sigma}c_{i,\sigma}^\dagger c_{i+1,\sigma}$ including the periodic bond, Eqs. (37)–(38) give the dimensionless Hamiltonian
$$
 H_e(\tau)=D-e^{i\phi}B-e^{-i\phi}B^\dagger,\qquad
 D=12\sum_i n_{i\uparrow}n_{i\downarrow}+4\sum_i n_i n_{i+1},
$$
$$
 \phi=a A_{\rm cl}(t)=2\sin^2(\tau/40)\cos(\tau/2),
 \qquad 0\le \tau\le40\pi .
$$
All eight links stay active. One chain is one emitter. The Fock comparison uses the third and fifth harmonics polarized along the chain, initially in vacuum. With frequencies $\omega_h=h\omega_L$ the vector potential normalization in Eq. (2) gives
$$
 \gamma=\frac{a g_0}{\sqrt{\omega_L}}=2.3204818124\times10^{-7},\quad
 P=\sum_{h=3,5}\frac{a_h+a_h^\dagger}{\sqrt h},\qquad
 H_F=H_e+\sum_{h=3,5}\frac h2 n_h+\gamma\,(\partial_\phi H_e)P .
$$
Thus the polynomial uses $g=\gamma$ and the source $(\partial_\phi H_e)/\sqrt h$ for harmonic $h$. The current sign can be reversed in both modes by photon parity without affecting the quantities reported here. This benchmark tests the **linear** fluctuation vertex of a classical Peierls drive. Expanding the entire Peierls exponential in a quantum field would also give a second-order contact vertex and would change the problem. I compare with the finite-coupling Fock evolution requested in the review, without identifying its coefficients with digitized values from the many-emitter plots.

### Correlated preparation

The half-filled spin-balanced sector has $\binom84^2=4900$ configurations, ordered by up orbitals then down. A wrapped hop has sign $(-1)^3$. Diagonalizing for the lowest two energies of $H_e(0)$ gives $29.36027841361$ and $29.60294933432$ in hopping units. Spin rotation symmetry and the even electron number ensure a ground state is present in this sector. The normalized lowest vector is used without dimerization.

A signed translation, interchange of the spin species, and simultaneous site reflection with particle-hole conjugation have ground-state signs $(-1,+1,+1)$. The last permutation reverses and complements each eight-bit word. Particle-hole conjugation with staggered sign and spatial reflection each reverse the hopping direction and their product preserves it. At half filling $D$ is invariant. The script verifies commutation with $B,H_e(0)$ and constructs one normalized vector per surviving signed orbit. The exact restricted electronic dimension is 209. The full-space ground-state residual and reconstruction error are each below $10^{-10}$, and the hopping and Hamiltonian intertwining errors in Frobenius norm are below $10^{-11}$. Both optical solvers use these electronic matrices.

### Two independent optical calculations

The first solver integrates the six creation-polynomial vectors by adaptive DOP853 with relative tolerance $3\times10^{-11}$, absolute $3\times10^{-13}$, in the interaction picture of the modes. It evaluates the pulse directly. The second evolves **unscaled complex amplitudes** on the entire Fock simplex $n_3+n_5\le K$, including the annihilation terms, their reverse transitions and oscillator energies. The retained dimensions at $K=2,3,4$ are respectively 6, 10 and 15 per electronic state. Only transitions outside the simplex are dropped. Observables are evaluated on the normalized state embedded in the full Fock space, by annihilating once or twice and by summing occupation probabilities. In particular, to avoid cancellation of the vacuum variance, compute the shift as
$$
 \|a_h\psi\|^2-|\langle a_h\rangle|^2
 -|\langle a_h^2\rangle-\langle a_h\rangle^2| .
$$
No division by $\gamma$ is made until these moments are formed. Each free harmonic completes an integer number of cycles at the endpoint, so the two frames agree there.

The Fock solver uses order-32 Taylor steps. In the local step coordinate $u=(\tau-\tau_j)/\Delta\tau$, expand $\phi=\cos(\tau/2)-[\cos(0.55\tau)+\cos(0.45\tau)]/2$. For coefficients $e_k$ of $\exp(i\phi)$ use $k e_k=i\sum_{l=1}^k l\phi_l e_{k-l}$. At each order form the two convolutions of the state coefficients with $e_k,\bar e_k$, apply $B,B^\dagger$ and the photon matrix $\gamma P$, and divide the resulting right-hand side of the Schrödinger equation by the next order. The script subtracts an irrelevant constant electronic energy, 56 for Taylor and 30 for the adaptive solver. An additional Taylor run replaces $\gamma P$ with the one-way multiplication matrices of the polynomial, with no ladder square roots or coupling. It isolates frame and integrator differences from finite-coupling effects.

### Measured agreement

Let $s_h$ be the minimum variance shift divided by $\gamma^2$, $c_{35}=\langle a_3^\dagger a_5\rangle_c/\gamma^2$, and $b_{35}=\mathrm{Cov}(n_3,n_5)/\gamma^4$. For the source use the corresponding zero-coupling coefficients. For the Fock runs divide by the **actual** coupling powers. All windows end with the drive. Eq. (10) of the paper uses vacuum variance $1/4$, half of the variance here. Its dB convention gives $-10\log_{10}(1+2\gamma^2 s_h)$, with a single-emitter fifth-harmonic leading signal of about $3.91\times10^{-14}$ dB at the stated coupling.

| Calculation | $s_3$ | $s_5$ | $\Re c_{35}$ | $\Im c_{35}$ | $b_{35}$ |
|---|---:|---:|---:|---:|---:|
| Adaptive source | 0.06407659019 | −0.08363348180 | −0.02057260228 | 0.04151258090 | 71.17800989 |
| Taylor source, 1536 steps | 0.06407659017 | −0.08363348179 | −0.02057260229 | 0.04151258090 | 71.17800989 |
| Fock, $K=3$, 1536 steps | 0.06407659019 | −0.08363348179 | −0.02057260228 | 0.04151258090 | 71.17800989 |
| Fock, $K=3$, $500\gamma$, 1024 steps | 0.06408081358 | −0.08363358435 | −0.02057206375 | 0.04151192681 | 71.17741184 |
| Fock, $K=3$, $1000\gamma$, 1024 steps | 0.06409348325 | −0.08363389211 | −0.02057044828 | 0.04150996458 | 71.17561768 |

Recorded absolute differences from unrounded data are as follows. The first numerical column is the maximum over both shifts and both real components of the complex correlation.

| Comparison | First four | Number covariance |
|---|---:|---:|
| Adaptive source vs refined Fock at $\gamma$ | $1.02\times10^{-11}$ | $5.83\times10^{-10}$ |
| Refined Taylor source vs refined Fock at $\gamma$ | $1.69\times10^{-11}$ | $2.40\times10^{-9}$ |
| Taylor source, 1024 vs 1536 steps | $2.01\times10^{-13}$ | $3.13\times10^{-11}$ |
| Fock $K=3$ at $\gamma$, 1024 vs 1536 steps | $9.67\times10^{-14}$ | $9.72\times10^{-12}$ |
| Fock $K=2$ vs $3$ at $\gamma$, 1024 steps | $2.51\times10^{-12}$ | $3.02\times10^{-10}$ |
| Fock $K=3$ vs $4$ at $1000\gamma$, 1024 steps | $2.52\times10^{-10}$ | $5.30\times10^{-8}$ |

The weak signal makes the last digits sensitive to integrator roundoff. To resolve the physical correction, keep the Taylor mesh fixed. At $500\gamma$ and $1000\gamma$ the $K=3$ number covariance coefficients differ from the Taylor source by $-0.000598054$ and $-0.00239221$. Across all five real entries the signed correction ratios range from 3.9998 to 4.0008, consistent with the predicted quadratic correction after division. The fourth photon sector changes the larger-coupling result much less than this effect. These are convergence checks, with no rigorous enclosure of time-stepping error.

Run **python -I -B -X utf8 uniform8.py** with NumPy, SciPy, Numba and threadpoolctl. See [the uniform-chain output](uniform8.txt). This small-chain calculation retains the electronic sector exactly and still has combinatorial electronic cost as length grows.

## A switched drive with exact spatial contraction at this order

Use open even length $L$, half filling, hopping one, $U=12$, $V=4$. On an active nearest-neighbor bond let $B=\sum_\sigma c^\dagger_{i,\sigma}c_{i+1,\sigma}$, and use
$$
 H_{\rm bond}=-(e^{\mathrm i A}B+e^{-\mathrm i A}B^\dagger)
  +U(n_{i\uparrow}n_{i\downarrow}+n_{i+1,\uparrow}n_{i+1,\downarrow})
  +V n_i n_{i+1},\quad
 J_{\rm bond}=-\partial_A H_{\rm bond}.
$$
The onsite $U$ is present also on isolated sites. In each pulse $s\in[0,2\pi]$ use $A=2\sin^2(s/2)\cos s$. The detected harmonics are 3 and 5. Their phases repeat on each pulse. The three pulses use successively the odd, even, odd sets of left endpoints for the active bonds. The electronic initial state is a product of two-electron ground states on odd bonds. Only a six-dimensional two-electron dimer block is diagonalized. During the middle pulse particles can leave their initial dimers. There is no factorization into independent emitting dimers for the full drive.

Within a pulse disjoint even-fermion gates commute at all pairs of times, also over the polynomial ring. Thus the same polynomial bond propagator $G$ can be used on all active links. This is exact for the chosen pulses. It does not use a small time step to approximate simultaneous overlapping bonds.

Group the sites into cells $(1,2),(3,4),\ldots$. Expand the middle-layer gate as
$$
 G(z)=\sum_{\alpha=1}^{16} E_\alpha\otimes R_\alpha(z)
$$
on the right site of one cell and left site of the next, using the sixteen matrix units on a four-state site. For each cell first apply the first-pulse $G$ to its prepared dimer. Apply $R_\alpha$ on its left site and $E_\beta$ on the right, followed by the final pulse $G$ on the cell. The open ends use the isolated-site propagator. The resulting polynomial tensor has two virtual indices of size at most 16. Internal fermion signs are included in the bond matrices computed in site-ordered Fock basis. No odd-operator exchanges across nonadjacent sites are needed.

Include the cumulative power as a further virtual index. A local monomial of degree vector $j$ connects incoming power $i$ to $i+j$ if allowed. The maximum numerical bond dimension is therefore $D=16\cdot6=96$. Leave the power open at the final end of a double-layer contraction to get the entire $6\times6$ Gram matrix. The cost after solving the local pulse is $O(16 L D^3)$ time and $O(16D^2)$ working memory in a sequential implementation. Additional overlapping layers can increase the dimension exponentially in the number crossing a spatial cut.

### An independent size check

The finite pulse schedule also implies an interpolation test. Let $F(w,z)$ be the overlap of the generated ket and bra, using independent variables for the bra coefficients. Keep degree at most two on each side. The constant is one. The coefficients of $\log F$ are connected ordered cumulants. To see the size dependence, attach separate variables to each pulse bond and remove the common unperturbed electronic circuit. An insertion then acts within at most three adjacent initial cells, lying within one cell of its assigned cell (assign a middle bond to the cell on its left). This follows by conjugating backwards through the preceding disjoint layers. Partial-pulse evolution on the insertion bond does not increase this bound. The initial cells are independent, so disconnected sets of insertion supports factor, even for the ordered bra and ket series. Their mixed coefficients in the logarithm vanish by setting all other variables to zero and taking the logarithm of a product.

For at most four insertions the remaining anchor positions form a connected chain with successive sorted gaps at most two. Their span is at most six cells. For each shape all interior translates give the same coefficient. Only terms anchored at the first or last cell can see a missing middle bond, with a fixed number of affected translates once both ends cannot be reached at once. Consequently each $\log F$ coefficient is affine in cell count for at least ten cells. The centered second moments are affine before taking absolute values. For the number covariance expand the exponential back to degree four. The degree-four polynomial in cell count coming from four singleton factors cancels in $\|v_{12}\|^2-N_1N_2$. What remains has degree at most three. This allows an extrapolation from four lengths with no fit of a physical decay law.

## Switched-drive results and limits

The table reports the coefficients in the two variance shifts, the magnitude of the connected normal correlation coefficient, and the number covariance coefficient. The fifth harmonic squeezes in this weak-coupling limit.

| Sites | Third shift | Fifth shift | Normal cross | Number covariance |
|---|---|---|---|---|
| 4 | 0.634736 | −0.885623 | 0.364410 | 5.89717 |
| 8 | 5.45143 | −2.01692 | 0.630138 | 12.6241 |
| 32 | 26.9900 | −8.43854 | 2.64929 | 68.9950 |
| 64 | 55.4322 | −17.0060 | 5.34340 | 158.784 |
| 128 | 112.307 | −34.1419 | 10.7320 | 375.643 |

A separate four-site propagation of the whole-chain equations, with the simultaneous bond sums in the generator, agrees in every Gram entry within $3\times10^{-10}$ in the recorded run. Tightening the local DOP853 relative tolerance from $10^{-9}$ to $10^{-11}$, with absolute tolerance one hundredth of each, changes every listed observable by less than $2\times10^{-7}$ after division by one plus its absolute value. At 32, 64 and 128 sites the interpolation from 20 through 26 sites agrees within $10^{-5}$ for the centered second moments and $10^{-3}$ for the number covariance. These are numerical diagnostics of the optical coefficients, not estimates of higher powers in the coupling.

The uniform and switched rows at length eight have different initial states, pulse schedules, frequencies and coupling conventions. They are separate experiments. The bond bound and linear spatial cost rely on the switched model's finite light cone. The residual estimate has not been evaluated for a growing sequence of always-on correlated chains, so scalable long-pulse accuracy remains open.

Run **python -I -B -X utf8 check.py** with NumPy, SciPy and threadpoolctl. The script includes the independent four-site propagation, the size sweep and the interpolation checks.
