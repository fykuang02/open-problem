# Recovering a prescribed square-grid profile

Use the periodic tori and exact spin counts of [the main note](README.md), and the density functions and contact interval $C_\mu$ of [INFINITE.md](INFINITE.md). In particular $r=5/6$ denotes total density, $\mu$ supports the convex function $e(u)$ at $r$, and
$$
 e(u)=e(r)+\mu(u-r) \quad (u\in C_\mu).
$$
Fix a positive integer $k$. Partition $[0,1)^2$ into the $k^2$ half-open squares $S_i$ of side $1/k$. Let $u,b$ be constant on these squares with values satisfying
$$
 u_i\in C_\mu,\qquad |b_i|\le m(u_i),\qquad k^{-2}\sum_i u_i=r .
$$
Write $\widehat f(j)=\int_{[0,1)^2} e^{2\pi i j\cdot s} f(s)\,d^2s$ for $j\in\mathbb Z^2$.

For every window $[E_0(L),E_0(L)+w_L]$ with $w_L/L\to\infty$ and $w_L/V\to0$, there are density matrices $\rho_L$ supported in that window of the **unperturbed** Hamiltonian with $N_\uparrow=N_\downarrow=5V/12$, such that simultaneously for every fixed $j\in\mathbb Z^2$,
$$
 \rho_L(B_{2\pi j/L}^\dagger B_{2\pi j/L})\longrightarrow|\widehat b(j)|^2,
 \qquad
 \rho_L(Z_L(j)^\dagger Z_L(j))\longrightarrow|\widehat u(j)|^2 ,
$$
where $Z_L(j)=V^{-1}\sum_x e^{2\pi i j\cdot x/L} n_x$ and $n_x$ counts both spins. The same sequence works for all fixed indices. In fact the states can be taken **pure**, even for points of the closed convex hull of the profile data in the topology of coordinatewise convergence. The vectors need not be energy eigenvectors.

## 1. Local states and rounding the areas

For each $i$ take an even translation-invariant infinite state at total density $u_i$ with energy density $e(u_i)$ and pair mean $b_i$. Such a state exists by taking a maximizer for $m(u_i)$ and mixing two gauge rotations with opposite pair means along the desired complex direction. When $m(u_i)=0$ the mean is already zero. Average over spin rotations, preserving all these quantities and giving each spin density $u_i/2$. The prescribed grid then has mean energy density
$$
 k^{-2}\sum_i e(u_i)=e(r).
$$

Let $S_{i,L}=\{x:x/L\in S_i\}$ with site representatives in $\{0,\ldots,L-1\}^2$. Each side length differs from $L/k$ by at most one. Thus for $L\ge k$,
$$
 \sum_i\left||S_{i,L}|-V/k^2\right|\le 2kL+k^2\le3kL.
$$
Writing $d=r/2$, we get
$$
 \left|\sum_i e(u_i)|S_{i,L}|-e(r)V\right|\le24kL,\qquad
 \left|\sum_i (u_i/2)|S_{i,L}|-dV\right|\le3kL,
$$
since $|e(u_i)|\le8$ and $0\le u_i/2\le1$. We do not require integer counts in the separate cells.

Choose integers $h=h_L\to\infty$ such that $khL=o(w_L)$, for example $h=\lfloor\sqrt{w_L/(kL)}\rfloor$ eventually. Then $kh/L\to0$. Subdivide each $S_{i,L}$ into an $h$ by $h$ array of rectangles by splitting each coordinate as evenly as possible. All resulting rectangles $T$ are nonempty for sufficiently large $L$. Their longest sides $d_T$ are at most $\lceil L/(kh)\rceil\le 2L/(kh)$. In particular
$$
 D:=\sum_T d_T\le 2khL,\qquad
 \sum_T |T|^2/V^2\le\max_T |T|/V\le4/(kh)^2 .
$$

## 2. Product state before correcting counts

Apply [RECOVERY, Sections 1–2](RECOVERY.md) inside each $T\subset S_{i,L}$ with initial marginal from cell $i$. With $H_T$ the open Hamiltonian and $D_T$ the sum of $\Delta_x$ over centers whose entire support lies in $T$, this gives an even state with
$$
 \big|\langle H_T\rangle-e(u_i)|T|\big|\le1000d_T,\qquad
 \big|\langle D_T\rangle-b_i|T|\big|\le1000d_T,
$$
and for each spin
$$
 \langle N_{T,\sigma}\rangle=(u_i/2)|T|,\qquad
 \big|N_{T,\sigma}-(u_i/2)|T|\big|\le 80d_T
 \quad\text{on the occupied count sectors}.
$$
Indeed those two sections use only the starting values of the two means. The random coarse count intervals have the same widths for every density, the five aggregate constraints preserve both means, and the subdivision and boundary costs are density independent. No division by either local occupancy or vacancy occurs. This covers $u_i=0,2$ as well.

Take the independent fermionic product $\omega_L$ of these even states. Restoring the seam bonds, including periodic seams, costs at most $4D$ by counting the two forward boundaries of each rectangle. Hence
$$
 |\omega_L(H)-e(r)V|\le 1004D+24kL\le2032khL .
$$
The support bound on the two spin counts in this product is
$$
 |N_\sigma-dV|\le80D+3kL\le163khL . \tag{1}
$$
This includes the rounding error of the macroscopic grid.

## 3. Fourier weights in the product

Put $q=2\pi j/L$ and let $D_{T,j}$ be the same sum as $D_T$ with phase $e^{iq\cdot x}$ on each center. Set $C_j=V^{-1}\sum_T D_{T,j}$. The missing centers are bounded by $4D$, so $\|B_q-C_j\|\le4D/V$. For fixed $j$ the phase varies on any $T$ by at most $\delta_j=4\pi\|j\|_1/(kh)$. Replacing it by one representative value in each of two sums gives
$$
 \left|\omega_L(D_{T,j})-b_i\sum_{x\in T}e^{iq\cdot x}\right|
 \le1000d_T+2\delta_j |T| .
$$
The first replacement uses $\|\Delta_x\|\le1$ and the second uses $|b_i|\le1$. For the sum of $e^{iq\cdot x} n_x$ on $T$, the corresponding bound is $4\delta_j |T|$ since $\|n_x\|,u_i\le2$ and its unweighted sum has exactly the prescribed expectation. After summing and dividing by $V$, the errors tend to zero. The comparison sums converge by Riemann summation on the fixed grid. Thus
$$
 \omega_L(C_j)\to\widehat b(j),\qquad \omega_L(Z_L(j))\to\widehat u(j).
$$

For $C_j$ the difference between the second moment $\omega_L(C_j^\dagger C_j)$ and $|\omega_L(C_j)|^2$ is nonnegative and at most $\sum_T|T|^2/V^2$. Cross terms between distinct rectangles cancel by product factorization of even observables. The corresponding bound for $Z_L(j)$ is four times as large. Both vanish as $h\to\infty$. Reinstating the missing centers costs at most $8D/V$ in the pair second moment. This proves the two desired limits in the product state.

## 4. Global number correction and spectral projection

Measure both spin counts on the full torus. The energy and all the indicated second moments commute with these measurements. Their averages are unchanged. Correct the two counts in each outcome by [the normalized particle channels](RECOVERY.md) on the **whole** torus. By (1) at most $326khL$ steps are needed. The counts move monotonically toward their targets, so both occupancies and vacancies are at least $V/3$ for all sufficiently large $L$, since $kh/L\to0$ and $d=5/12$. This argument uses no analogous bound on a single rectangle.

One step changes the energy density by at most $72/V$ and any pair weight by at most $60/V$. The charge-weight cost is at most $48/V$, since its expansion is a sum of $n_x n_y$ with absolute coefficients summing to one, each operator having norm at most four and support on at most two sites. Thus both weight errors tend to zero uniformly in $j$. Averaging the corrected outcomes gives a state of exact counts with expected excess energy at most
$$
 (2032+72\cdot326)khL+8L\le25512khL=o(w_L)
$$
using $E_0(L)\ge e(r)V-8L$. The first moments of the pair fields now vanish by number conservation. Only their second moments enter the claim.

Finally project onto the stated energy window and normalize. The discarded mass is at most $25512khL/w_L=o(1)$. Projecting a purification bounds the change of an observable of norm $C$ by $2C$ times the square root of the discarded mass. Here $C\le1$ for pair weights and $C\le4$ for charge weights. This proves the simultaneous limits. Fixed finite mixtures of the resulting density matrices also realize the corresponding convex combinations of the **squared** Fourier moduli, by linearity.

## 5. Pure vectors for all fixed indices

First take one deterministic profile. For $F=B_q$ or $Z_L(j)$ let $c$ be its respective complex Fourier coefficient $\widehat b(j)$ or $\widehat u(j)$. In the product state of Section 3,
$$
 \omega_L\big((F-cI)^\dagger(F-cI)\big)\to0,\qquad
 \omega_L\big((F-cI)(F-cI)^\dagger\big)\to0 .
$$
Indeed the variance calculation works in both orders by factorization across rectangles and the same norm bounds. The missing-center error tends to zero as before. Applying
$$
 F^\dagger F-|c|^2 I=F^\dagger(F-cI)+c(F^\dagger-\overline c I)
$$
to a purification gives $\omega_L((F^\dagger F-|c|^2 I)^2)\to0$ by the triangle inequality and $\|F\|\le2$.

This last squared deviation commutes with both counts. It is preserved in expectation by the global count measurement, and changes by $o(1)$ under the subsequent corrections. In detail, $(B_q^\dagger B_q)^2$ expands into terms on at most $20$ sites of norm at most one with absolute coefficients summing to one. For $(Z_L(j)^\dagger Z_L(j))^2$ the corresponding bounds are four sites and norm $16$. The one-step channel estimate of [RECOVERY, Section 4](RECOVERY.md) therefore gives
$$
 \frac{2\cdot20\cdot 1\cdot3}{V}=\frac{120}{V},\qquad
 \frac{2\cdot4\cdot16\cdot3}{V}=\frac{384}{V}
$$
respectively. The first powers already have the bounds of Section 4. The total number of steps is $o(V)$, and the final projection again changes these bounded observables by $o(1)$.

Enumerate the two families of positive observables $F^\dagger F$ over all fixed integer indices by $O_{L,s}$, $s\ge1$, and denote the profile targets by $v_s$. Thus $0\le O_{L,s}\le4I$ and $0\le v_s\le4$. The projected density matrix satisfies
$$
 \rho_L\left(\sum_{s\ge1} 2^{-s}(O_{L,s}-v_s I)^2\right)\to0
$$
by the uniform summable bound. Some unit vector $\psi_L$ in a spectral decomposition of this density matrix has expectation of the positive sum at most its average. It belongs to the same exact-count energy window and satisfies
$$
 \|(O_{L,s}-v_s I)\psi_L\|\to0
 \quad\text{for every fixed }s.
$$

## 6. Pure superpositions and closure

For any two tested observables the full-space commutator satisfies
$$
 \|[O_{L,s},O_{L,t}]\|\le1664/V.
$$
Indeed each is a $V^{-2}$ sum over ordered pairs of centers with phases of modulus one. Each summand before the prefactor is even, of norm at most four, with support in the two radius-one neighborhoods. For each first ordered pair, at most $4\cdot13V$ second ordered pairs have a center within graph distance two of a first center. All other commutators vanish. Each remaining commutator has norm at most $32$, proving the estimate. No commutation of compressed matrices is needed.

For a finite convex combination, merge repeated target vectors and use Section 5 for each distinct profile vector $v^{(i)}$, obtaining unit vectors $\psi_L^{(i)}$. For two different target vectors choose a fixed $s$ with $v_s^{(i)}\ne v_s^{(l)}$. For $D=I$ or any fixed tested observable $D=O_{L,t}$,
$$
 (v_s^{(i)}-v_s^{(l)})\langle\psi_L^{(i)},D\psi_L^{(l)}\rangle
 =\langle\psi_L^{(i)},[O_{L,s},D]\psi_L^{(l)}\rangle+o(1)=o(1),
$$
by the two norm convergences and the uniform bound on $\|D\|$. This gives asymptotic orthogonality and vanishing cross terms for every fixed test. With convex weights $\alpha_i$, the vector $\sum_i\sqrt{\alpha_i}\,\psi_L^{(i)}$ has norm tending to one. After normalization it is a pure vector in the window with every fixed expectation converging to $\sum_i\alpha_i v_s^{(i)}$.

Finally, for a point in the coordinatewise closed convex hull, choose for each $n$ a finite combination approximating its first $n$ coordinates to within $1/n$. The corresponding pure construction has errors from that combination at most $1/n$ on these coordinates at every sufficiently large admissible $L$. Take strictly increasing size thresholds for successive $n$ and use the largest reached $n$ at each $L$. This proves simultaneous convergence for the whole countable family along all admissible sizes. The mean-square concentration of Section 5 is only claimed for a single deterministic target profile.
