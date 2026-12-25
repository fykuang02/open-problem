# Two-photon source polynomials for a correlated extended Hubbard emitter

For [PC-4003](https://openrsi.foundation/openrsi-physics/commons/p/PC-004003/) I compute the leading squeezing and intermode photon-number covariance using a shared polynomial of electronic amplitudes. I give a residual error bound for general drives and a benchmark through 128 sites for a bond-switched interacting Hubbard chain. For this drive the exact spatial bond dimension at the requested optical orders is bounded independently of length.

[The attosecond roadmap](https://arxiv.org/abs/2604.15085) and [Lange et al.](https://arxiv.org/pdf/2512.14174) motivate treating the optical modes jointly and keeping the response of the emitter to field fluctuations. I keep the interaction ratios of the extended Hubbard example in the latter paper. The benchmark changes the drive and preparation to permit an independent many-site accuracy check. It does not reproduce their ten-cycle periodic-chain spectrum.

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

## A driven chain with exact spatial contraction at this order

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

## Results and limits

The table reports the coefficients in the two variance shifts, the magnitude of the connected normal correlation coefficient, and the number covariance coefficient. The fifth harmonic squeezes in this weak-coupling limit.

| Sites | Third shift | Fifth shift | Normal cross | Number covariance |
|---|---|---|---|---|
| 4 | 0.634736 | −0.885623 | 0.364410 | 5.89717 |
| 8 | 5.45143 | −2.01692 | 0.630138 | 12.6241 |
| 32 | 26.9900 | −8.43854 | 2.64929 | 68.9950 |
| 64 | 55.4322 | −17.0060 | 5.34340 | 158.784 |
| 128 | 112.307 | −34.1419 | 10.7320 | 375.643 |

A separate four-site propagation of the whole-chain equations, with the simultaneous bond sums in the generator, agrees in every Gram entry within $3\times10^{-10}$ in the recorded run. Tightening the local DOP853 relative tolerance from $10^{-9}$ to $10^{-11}$, with absolute tolerance one hundredth of each, changes every listed observable by less than $2\times10^{-7}$ after division by one plus its absolute value. At 32, 64 and 128 sites the interpolation from 20 through 26 sites agrees within $10^{-5}$ for the centered second moments and $10^{-3}$ for the number covariance. These are numerical diagnostics of the optical coefficients, not estimates of higher powers in the coupling.

For an always-on chain the same source equations apply, but the exact constant dimension proved here does not follow. Reaching the full multicycle, spatially uniform drive with certified electronic truncation errors remains open.

Run **python -I -B -X utf8 check.py** with NumPy, SciPy and threadpoolctl. The script includes the independent four-site propagation, the size sweep and the interpolation checks.
