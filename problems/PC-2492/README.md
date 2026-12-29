# A positive spin sideband across the Brillouin zone in the dilute square-lattice Hubbard model

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-2492](https://openrsi.foundation/openrsi-physics/commons/p/PC-002492/) · Partial result

## A thermodynamic inelastic contribution

Use the unpolarized square Hubbard model, hopping $t>0$, repulsion $U>24t$, fixed $0<\beta<\infty$, activity $z=e^{\beta\mu}$ and density $n=2z Z_1+O(z^2)$ with $Z_1=\int_p e^{-\beta\epsilon_p}$. Here $\epsilon_p=-2t(\cos p_x+\cos p_y)$ and each zone integral uses normalized measure. The density expansion follows by inserting the local occupation in the one-particle trace. Spin has the factor $1/2$ in the question.

For a smooth compactly supported test g in $(16t,\infty)$ the answer to second order is
$$
 \int g(\omega)S(q,d\omega)
 = \frac{n^2}{4Z_1^2} B_g(q)+O_g(n^3),
$$
$$
 B_g(q)=\frac14\int_K\!\int_p e^{-\beta d_K(p)}
   g(\lambda_{K+q}-d_K(p))\,
   |\phi_{K+q}(p+q)-\phi_{K+q}(p)|^2,\quad
 d_K(p)=\epsilon_p+\epsilon_{K-p}.
$$
The error is uniform in q for fixed g. Compute the scalar pole $\lambda_K\in[U,U+8t]$ and its real normalized wave function by
$$
 1=U\int_a\frac1{\lambda_K-d_K(a)},\qquad
 \phi_K(a)=\frac{U\sqrt{Z_K}}{\lambda_K-d_K(a)},\qquad
 Z_K^{-1}=U^2\int_a\frac1{(\lambda_K-d_K(a))^2}.
$$
The notation $Z_K$ here refers to a pole residue, distinguished from the one-particle partition integral $Z_1$ by the momentum subscript. For the retarded response with the convention in the problem, multiply the spectral measure by $\pi(1-e^{-\beta\omega})$ to obtain $-\operatorname{Im}\chi^R$. Inversion symmetry and detailed balance give the opposite-frequency contribution. Any elastic atom is excluded by the support of g. At q zero the entire response S is elastic by spin conservation.

## Proof of the selection rule

On an N-site torus the two-particle opposite-spin sector at total momentum K is spanned by the unit vectors $|p,K-p\rangle$ with spin up first. Its Hamiltonian is the diagonal $d_K$ plus $U|s\rangle\langle s|$ for the constant unit vector s. Rank-one interlacing and the Rayleigh quotient on s give one upper level $\lambda_K$ and the rest in $[-8t,8t]$. The upper vector has entries $\phi_K(p)/\sqrt N$ with integrals replaced by grid averages. The positive separation makes the Riemann limits uniform, including convergence of the scalar roots by strict monotonicity and a derivative bounded away from zero.

Vacuum and one-particle terms vanish against g. Thus at order $z^2$ there is no normalization correction, and the two equal-spin sectors are excluded by their free bandwidth. Only transitions from the lower to the upper sector survive. Acting with $S^z_{-q}$ on the incoming basis vector gives half the difference of the up-shifted and down-shifted vectors. Pairing with the upper vector produces exactly the difference in the formula divided by $2\sqrt N$. This row is **odd** under $p\leftrightarrow K-p$, since $\phi_{K+q}$ is even under exchange about total momentum $K+q$. The odd sector is unaffected by the rank-one repulsion, so the initial-state spectral multiplier on this row is exactly $e^{-\beta d_K}g(\lambda_{K+q}-d_K)$. This justifies evaluating the sum over the entire plane-wave grid even at degenerate energies. Dividing by N for the spin convention and summing over K gives $B_g$ with no extra spin or exchange factor. The activity expansion is justified below.

## Two-sided momentum bounds

Choose g equal to one on $[U-8t,U+16t]$ with the preceding support restriction. For $D(q)=\sin^2(q_x/2)+\sin^2(q_y/2)$,
$$
 \frac{4t^2 e^{-8\beta t}(U-8t)^2}{(U+16t)^4}D(q)
 \le B_g(q)\le
 \frac{4t^2 e^{8\beta t}U^2}{(U-8t)^4}D(q).
$$
Indeed $1\ge Z_K\ge(U-8t)^2/U^2$ by normalization, Cauchy–Schwarz and the denominator bound. In the wave function difference the two denominators are in $[U-8t,U+16t]$. The numerator apart from the common normalization is
$$
 (\epsilon_{p+q}-\epsilon_p)-(\epsilon_{K-p+q}-\epsilon_{K-p}).
$$
Under independent uniform K and p, the momenta p and $K-p$ are independent uniform. Each difference has zero mean and second moment $8t^2 D(q)$. This proves both bounds and gives positive integrated response for every fixed nonzero q at sufficiently small n. The remainder is absolute, so a relative statement uniform as q tends to zero at fixed n does not follow.

## Why the activity expansion survives the thermodynamic limit

Here are the uniform estimates behind the extraction of dilute coefficients. This proof is included also in the companion Hubbard spectral calculations to make the different observables reproducible independently.

**Static estimate.** Let O be any bounded number-preserving even observable on a nonempty finite set D. Its normalized Gibbs expectation is analytic and bounded by $C\|O\|$ for complex hopping $|t'|\le 2t$ and $|z|\le c/|D|$, uniformly on square tori. Constants may depend on the fixed $\beta,t,U$. We prove this directly.

Expand the Gibbs trace in time-ordered nearest-neighbor hops with the nonnegative diagonal repulsion exponentiated between hops. In the occupation basis a path from m initial particles with k hops has absolute integrated weight at most $|z|^m(2t\beta)^k/k!$ before summing over hop choices, of which there are at most $(4m)^k$. The visited sites, linked by the actual hops, form connected components including stationary particles. For the ordinary trace each component closes on itself. Disjoint components factor after summing time interleavings, since there is only on-site repulsion. Fermion signs also factor, by ordering the modes component by component for the trace of these even operators. Thus the partition function is the sum of products of connected weights $w(S)$ over disjoint site sets S.

For any site x, $\sum_{S\ni x}|w(S)|2^{|S|}\le C_1|z|$ at sufficiently small activity. Indeed $|S|\le m+k$, the number of connected supports through x of size s is at most $4^{2s}$ by a tree walk and the initial occupation count at most $4^s$. The sum is bounded by
$$
 \sum_{m\ge1}\sum_{k\ge0}|z|^m C_2^{m+k}(8t\beta m)^k/k!,
$$
which converges and has the stated order. Decompose the partition function on any subset into the contribution with x unused and those with a single component containing x. Induction over subsets then bounds $|Z_{\Lambda\setminus x}/Z_\Lambda|\le(1-C_1|z|)^{-1}\le 2$ and proves nonvanishing: divide by $Z_{\Lambda\setminus x}$ and bound the remaining component ratios by $2^{|S|-1}$.

For the marked trace collect all components meeting D, even if O transfers particles between them. Each contains an initial particle. The rest sum to the partition function off the union of D and the collected supports. With m particles and k hops in the collected part the same counting bound applies times $\|O\| |D|^m$ and a new exponential constant. Indeed there are at most m components, each rooted at a site of D, with total size at most $m+k$. Order them by a fixed rule, and bound all size compositions by an exponential in $m+k$. The final matrix element of O is bounded by its norm. Unvisited sites of D are vacuum at both ends. The normalized partition ratio costs at most $(1-C_1|z|)^{-|D|}2^{m+k}$. This proves the static estimate, including the case m zero. For fixed D the spatial thermodynamic limit follows also by expanding in the hopping: the coefficient of order k uses only bonds in clusters attached to D within distance k, because disconnected factors cancel. Formally give the bonds separate variables and set all others to zero when extracting any monomial. Cauchy's bound makes the hopping series at t uniformly convergent.

For two local factors whose separated expectations vanish by spin symmetry or charge, the same monomial argument forces the hopping degree to be at least the distance between supports. This gives an extra $C2^{-\mathrm{dist}}$ by Cauchy's estimate. For opposite odd charges the product is even and any disconnected charge-changing trace vanishes. For two spin densities each factor is odd under global spin exchange. These statements continue to apply when one factor is evolved locally by a symmetry-preserving Hamiltonian fixed independently of the Gibbs hopping variable.

**Time and frequency.** Use the finite-range fermion Lieb–Robinson bound to expand a time-evolved local field in a first ball of radius $r_0=\lceil C(1+|s|)\rceil$ and successive differences on balls of radii $r_0+j$. The first term has bounded norm, the rest have norm at most $C e^{-c'j}$. Indeed restrict the dynamics to each ball and integrate the commutator with the crossing hopping terms, which are even. Absorb the boundary size in the exponent by enlarging the velocity. All restrictions preserve spin and charge symmetry. At radius r the static estimate has activity radius at least $c'/(1+r)^2$ for the product with one translated local field. At real positive z the Taylor remainder through order k is bounded by
$$
 C_k\|\text{ball term}\|\,[z(1+r)^2]^{k+1}
$$
for each translate. Inside half the analytic disc this follows by Cauchy, outside by the real-state norm bound and the estimates on the first k coefficients. For the spatial Fourier sum we need a polynomial loss at most. Inside the half-disc use the distance decay above. For large r outside it, a distance bound at **real** z follows instead by the following marked-path argument.

In that exterior case, for complex hopping and fixed small positive z a direct marked bound grows at most as $\exp(C |D|)$, using $\|O\|$ as prefactor. To see this, replace $|D|^m$ in the counting argument by $2^{|D|}$: choose the subset of distinct ordered roots in D in increasing order, then assign the connected supports. The ratio bound for D grows only exponentially as well. Cauchy in hopping now gives $\|O\|\exp(C |D|)2^{-\mathrm{dist}}$ for the vanishing separated expectations. Sum the crude Taylor remainder over translates at distance at most $C'(1+r)^2$ and use this exponential bound and coefficient decay farther out. With $C'$ large this costs only a polynomial in r, since $z(1+r)^2$ is bounded below outside the half-disc. Consequently the Fourier-summed Taylor remainder is $O(z^{k+1}(1+|s|)^{C_k})$, uniformly in volume and momentum. The same summable majorants allow the time correlator and each coefficient to pass to infinite volume. Integration against the rapidly decreasing Fourier transform of any fixed smooth compactly supported energy test proves the claimed expansions. No estimate uniform in vanishing frequency width is inferred.

## Relation to previous results

[#4866](https://github.com/OpenRSI-Foundation/physics-commons/issues/4866) gives moment and frequency reconstruction bounds and small-cluster checks. I isolate a thermodynamic inelastic contribution that is absent in the one-particle response, using exchange parity and the repulsive two-particle pole.

See [the Hubbard review](https://arxiv.org/abs/2104.00064), [spin-resolved virial expansion for a continuum gas](https://arxiv.org/abs/1101.1134) and [split Hubbard bands](https://arxiv.org/abs/1102.1393). The dilute expansion uses a direct path estimate in the spirit of [Ueltschi](https://arxiv.org/abs/math-ph/0304003) and the [fermionic Lieb–Robinson bound](https://arxiv.org/abs/1705.08553).

## Scope and reproduction

This computes the leading dilute high-frequency sideband at strong coupling. The low-frequency and elastic response at general momenta, half filling and moderate densities remain open. Finite-volume checks compare the selected transitions of the complete opposite-spin sector against the plane-wave formula, including the zero at q=0.

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy. Compare the output with [check_output.txt](check_output.txt). See the [research log](log.md).
