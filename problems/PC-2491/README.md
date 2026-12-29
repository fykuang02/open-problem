# Dilute Hubbard spectral response across the zone and a strict upper-band weight contrast

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-2491](https://openrsi.foundation/openrsi-physics/commons/p/PC-002491/) · Partial result

## Thermodynamic dilute response

Use the repulsive square-lattice Hubbard model with hopping $t>0$, interaction $U>0$, inverse temperature $\beta>0$, no field and activity $z=e^{\beta\mu}$. Write $\epsilon_k=-2t(\cos k_x+\cos k_y)$, $\int_p=\int d^2p/(2\pi)^2$ over the zone and $Z_1=\int_p e^{-\beta\epsilon_p}$. Density $n=2zZ_1+O(z^2)$ follows by expanding the site occupation around vacuum. Use the energy $E=\omega+\mu$, so physical frequencies relative to the chemical potential are obtained by subtracting $\mu$.

At total pair momentum K, define the opposite-spin Hamiltonian on the relative momentum a by
$$
 d_K(a)=\epsilon_a+\epsilon_{K-a},\qquad h_K=d_K+U|s\rangle\langle s|,\qquad s(a)=1.
$$
Write $\nu_K$ for the unit spectral measure of $h_K$ at s. This is a scalar quadrature problem, since for complex b off the real line its transform is
$$
 \langle s,(b-h_K)^{-1}s\rangle=G_K(b)/(1-UG_K(b)),\qquad
 G_K(b)=\int_a(b-d_K(a))^{-1}.
$$

For any fixed smooth compactly supported test g define $B_g(x,y)=[g(y)-g(x)-(y-x)g'(x)]/(y-x)^2$, with diagonal $g''(x)/2$. The retarded spectral measure per spin obeys, uniformly in k,
$$
 \int g(\omega+\mu)A(k,d\omega)=g(\epsilon_k)
 +\frac{n}{2 Z_1}\int_p e^{-\beta\epsilon_p}
 \left[U g'(\epsilon_k)+U^2\int B_g(\epsilon_k,E-\epsilon_p)\nu_{k+p}(dE)\right]
 +O_g(n^2).
$$
This includes arbitrarily chosen fixed smooth bins across the lower band as well as the upper band. The coefficient is evaluated at the true lattice dispersion. A contour inversion with fixed broadening is unnecessary.

To derive it first work on an N-site torus. In the particle-addition representation the Lehmann weight for adding to an m-particle eigenstate of energy $E_i$ is
$z^m e^{-\beta E_i}(1+z e^{-\beta(E_f-E_i)})$ divided by the partition function. At zero activity one recovers the free atom. Subtract the exactly free spectral measure at the same activity. The vacuum, normalization derivative and same-spin one-particle terms cancel. What remains at first order is the sum over the initial opposite spin p of
$$
 e^{-\beta\epsilon_p}\left[
 \langle k|g(h_{k+p}-\epsilon_p)|k\rangle-g(\epsilon_k)\right].
$$
Here the unit coordinate vector $|k\rangle$ has overlap $N^{-1/2}$ with s. Apply the second-order divided difference, using $(h_K-d_K(k))|k\rangle=(U/\sqrt N)s$. This gives the formula exactly before integration with normalized grid sums. For the limit, bounded spectral supports and polynomial approximation of the continuous divided difference reduce the coefficient to ordinary Riemann sums. The last section justifies the uniform remainder, applying it to the two orderings of the one-particle anticommutator.

## Upper-band consequence

For $U>16t$, $h_K$ has a single eigenvalue $\lambda_K\ge U$ above $8t$ by the rank-one min-max principle. The rest lies in $[-8t,8t]$. Denote by $Z_K$ the mass of this pole in $\nu_K$. Thus one can take a smooth test equal to one on $[U-4t,U+12t]$, zero below a threshold strictly between $12t$ and $U-4t$, with compact support. To first order its weight is
$$
 \frac{n}{2Z_1}\int_p e^{-\beta\epsilon_p}
 \frac{U^2 Z_{k+p}}{(\lambda_{k+p}-\epsilon_k-\epsilon_p)^2}.
$$
The bin may also be replaced by the exact indicated closed interval to leading order with $o(n)$ error. To see this squeeze with smooth tests from inside and outside avoiding the lower band. Both endpoints have zero leading mass: attaining either endpoint requires an extremal value of $\epsilon_p$, on a set of zero area. No claim of a hard finite-density gap is needed.

At $k=0$ the fraction is below one almost everywhere, since $\epsilon_k+\epsilon_p\le0$. At $k=(\pi,\pi)$ put $D=4t+\epsilon_p$ and $K=k+p$. Then $\int_a d_K(a)^2=2tD$ and $\int_a d_K(a)=0$. The Schur complement at s and the normalized eigenvector give, with $b=U-8t$,
$$
 \lambda_K\le U+2tD/b,\qquad Z_K\ge(1+2tD/b^2)^{-1}.
$$
Indeed the orthogonal block has norm at most $8t$ and the squared coupling to s is $2tD$. Put $y=(1-2t/b)D/U\in[0,1)$. For $U>16t$ we have $1-2t/b>Ut/b^2$, so $(1-y)^{-2}>1+2tD/b^2$ for $D>0$. This proves the fraction strictly exceeds one almost everywhere. The strictly separated coefficients imply the two comparisons to $n/2$ for all sufficiently small positive n at each fixed $\beta,t,U$.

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

[#4890](https://github.com/OpenRSI-Foundation/physics-commons/issues/4890) gives moment, periodization and reconstruction bounds. Here I compute the thermodynamic first-density response for a smooth test at every momentum, including a strict upper-band contrast with no ladder closure assumption.

For split bands see [Hansen, Perepelitsky and Shastry](https://arxiv.org/abs/1102.1393). See [the computational review](https://arxiv.org/abs/2104.00064) and [a half-filling calculation](https://arxiv.org/abs/2504.02614). The dilute expansion uses a direct path estimate in the spirit of [Ueltschi](https://arxiv.org/abs/math-ph/0304003) and the [fermionic Lieb–Robinson bound](https://arxiv.org/abs/1705.08553).

## Scope and reproduction

The expansion concerns positive temperature and sufficiently dilute doping. It does not resolve half filling, fixed moderate densities or a pointwise real-axis spectral density. A finite-volume check compares the divided difference to direct diagonalization and tests the two strict inequalities at U/t=20.

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy. Compare the output with [check_output.txt](check_output.txt). See the [research log](log.md).
