# PC-90679 | Strong-coupling staggered charge order with site phonons

**Partial result, milestone 1 and both gap bounds on the ordered side.** I obtain a nonempty open region of *finite* parameters with
$$
 \liminf_{L\to\infty}M_L>0,\quad
 \liminf_{L\to\infty}\Delta_c(L)>0,\quad
 \liminf_{L\to\infty}\Delta_s(L)>0 .                            \tag{1}
$$
One sufficient region is $500<U/\omega_0<501$ and $0<t/U<e^{-500}$. All estimates are uniform over large even lengths at each fixed point of that region. I also bound the internal splitting of the two low symmetry sectors exponentially in length. This proves order where both scenarios in the question allow it. I do **not** settle the disputed Luther–Emery region or order everywhere.

The physical starting point is the strong-coupling competition between diagonal and exchange processes in [Zhao et al.](https://arxiv.org/abs/2209.05498). The proof uses a strictly finite-depth rotation, then dualizes the staggered charge orientation to bond variables. This makes each symmetry sector accessible by a product-state estimate, including the seam. Section 4 proves the estimate in the form needed here, inspired by [Yarotsky's relatively bounded perturbation theorem](https://arxiv.org/pdf/math-ph/0412040). In particular we need no assumption of translation invariance of the transformed terms.

## 1. Product coordinates and symmetries

Add $U\hat N$ to the Hamiltonian, with $\hat N$ total electron number, and discard a constant per site. This leaves the three observables of the question unchanged, since the linear shifts cancel in the pair gap. Use a basis of on-site oscillators displaced to equilibrium at the local occupation $n=0,1,2$. Completing the square gives
$$
 D=\sum_i D_i,\qquad D_i=\omega_0 k_i+(U/2)u_i ,
$$
after the constant shift, where $k_i\ge0$ is the displaced oscillator quantum number and $u_i={\bf1}_{n_i=1}$. The local low subspace consists of empty and doubly occupied sites in their respective oscillator vacua. Write $Q_i={\bf1}_{D_i>0}$, with $D_i\ge\omega_0 Q_i$ for $r\ge2$.

Order the electron occupation basis by species and then by site. In each fixed $(N_\uparrow,N_\downarrow)$ space hopping inside the ring is hard-core hopping separately for each species, with sign multiplier $(-1)^{N_\sigma-1}$ on the closing bond. This follows by counting the particles crossed on that hop. First fix **both** seam multipliers to $(-1)^{L/2-1}$, and use this spin representation on *all* occupation sectors. Call it the reference Hamiltonian. Its $(L/2,L/2)$ restriction is physical. Each hopping term $V_e$ on a bond has norm at most $2t$, since the conditional changes of oscillator basis are unitary.

Introduce an orientation $s_i=(-1)^i(2n_{i\uparrow}-1)$, and use $(s_i,u_i,k_i)$ as on-site labels. They determine both occupations. Simultaneous reversal of both occupations and reflection of the oscillator about $x=-\alpha/K$ sends $(s_i,u_i,k_i)$ to $(-s_i,u_i,k_i)$ up to oscillator parity. Choose the phase $(-1)^{k_i}$ on basis vectors with $n_{i\uparrow}=0$ to remove this sign. The global operation $F$ reversing all orientations is a symmetry of the reference Hamiltonian, term by term. In the original occupation representation it exchanges raising and lowering for both species, preserving each real hopping plus its adjoint, including the closing sign. The staggered physical density is
$$
            O_i=(-1)^i(n_i-1)=s_i(1-u_i).
$$

## 2. A finite-depth rotation and its controlled remainder

For a bond $e$ let $P$ project onto its two low sites, $Q=1-P$, and $D_e$ be their on-site sum. Put
$$
 S_e=Q D_e^{-1} V_e P - P V_e D_e^{-1} Q ,
$$
where the inverse is only on $Q$. This bounded skew-adjoint generator commutes with $F$ and both particle numbers, has norm at most $4t/\omega_0$, and satisfies
$[S_e,D_e]=-(Q V_eP+P V_eQ)$.

Here and below $D_e^{-1}$ is the reduced inverse, set to zero on $P$. The operators $D_e S_e$ and $S_e D_e$ extend boundedly, since $D_e$ annihilates $P$ and cancels the reduced inverse on $Q$. On the full finite ring each $S_e$ commutes with the sum of the other on-site energies and is bounded in the graph norm of $D$. Its exponential and the inverse therefore preserve $\mathrm{Dom}(D)$. The first commutator identity on this domain permits norm-convergent commutator series for $\exp(S_e) D \exp(-S_e)-D$, by integrating the bounded commutator along the gate.

To fix the constants, color the bonds alternately $A,B$ and let $\mathscr A,\mathscr B$ be conjugations by the products of the gates of the respective colors. Our rotated Hamiltonian is $U_c H U_c^\dagger=\mathscr B\mathscr A(H)$ including the shifts of Section 1. Anchor on each $e=(i,i+1)$ the term
$$
 \mathscr B\mathscr A(V_e)+
 \begin{cases}
 \mathscr B[(\exp({\rm ad}\, S_e)-1)D_e],&e\in A,\\
 (\exp({\rm ad}\, S_e)-1)D_e,&e\in B .
 \end{cases}
$$
Summing these terms and $D$ gives the conjugate exactly because each color partitions the sites. The anchored operator lies on $[i-2,i+3]$ cyclically. Each local term is real, invariant under the global reversal and preserves both counts.

For $\xi=t/\omega_0\le1/100$ the decomposition of one anchored operator is as follows.

* The first-order term is $Q V_e Q$ since $P V_e P=0$.
* The second-order term has norm at most $160t\xi$. Its compression on all low sites of the support is the compression of
$$
             -P V_e Q D_e^{-1} Q V_e P .                          \tag{2}
$$
* The rest has norm at most $10^4 t\xi^2$.

Indeed each gate's adjoint generator has norm at most $8\xi$ on bounded operators. The $V_e$ term sees at most two gates in the first layer and three in the second. For the $D_e$ term the first commutator has norm at most $2t$ by its off-diagonal form. The subsequent series in that same gate is bounded by the ordinary exponential series since $1/(j+1)!\le1/j!$, with at most two further gates in the other layer. Thus the part of order $j+1$ of the sum has norm at most $4t(40\xi)^j/j!$. This gives both norm bounds. The same-bond second-order term is $[S_e,V_e]+\frac12[S_e,[S_e,D_e]]$, giving (2) on compression. A mixed term changes occupation parity on the endpoints of two different bonds, leaving some odd sites from a low input. Its compression is zero.

In (2) equal occupations have no allowed hop. For an empty–double bond the two spin choices give a diagonal energy $-a$ and a swap matrix element of modulus $b$, where
$$
 \begin{aligned}
 a&=2t^2\int_0^\infty e^{-U z-r(1-e^{-\omega_0 z})}\,dz
             \ \ge\ t^2/U,\\
 b&=2t^2\int_0^\infty e^{-U z-r(1+e^{-\omega_0 z})}\,dz
             \ \le\ 2t^2 e^{-r}/U .
 \end{aligned}                                                   \tag{3}
$$
Indeed each intermediate bond has two singles with total electronic cost $U$. A one-unit occupation change displaces the oscillator by coherent amplitude of magnitude $\sqrt{U/(2\omega_0)}$, from the coordinate displacement $|\alpha|/K$. For real amplitudes $v,w$ the kernel of $e^{-z\omega_0 k}$ between coherent states is $\exp[-(v^2+w^2)/2+vw e^{-z\omega_0}]$ by the number series. The two sites have the same initial and final displacements for return, opposite for a swap. All intermediate phase choices cancel. This gives (3) by the integral inverse and $1-e^{-\omega_0 z}\le\omega_0 z$.

Define $d_i=(1-s_i s_{i+1})/2$. The diagonal energy in (2) agrees on the low subspace with $a(d_i-1)$ since alternating charge means equal staggered orientations. Extend this diagonal term to every on-site label, assigning the resulting correction on high states to the local remainder. Discard $-a L$ and divide by $a$. We have obtained
$$
                 D/a+\sum_i d_i+\sum_X V_X' .                    \tag{4}
$$
Write $G=\omega_0/a$ and take $\lambda=t/U$. Each local perturbation in (4), with a fixed enlargement of its support permitted, satisfies
$$
 |\langle v,V_X' v\rangle|\le
  \eta G\sum_{i\in X}\langle v,Q_i v\rangle +\eta\|v\|^2           \tag{5}
$$
for **any prescribed small** $\eta>0$ by first choosing $r$ large and then $\lambda$ small. Here is a quantitative version for one label per bond. We have $a\le2t^2/U$ and $G\ge 1/(2r\lambda^2)$. The scaled first-order term of norm $\le 2/\lambda$ is sandwiched by the high projector. Subtract from the scaled second-order term the extended diagonal and the low-site swap on the bond (extended by zero on high states of that bond). The remaining term has norm at most $200r$ and zero low-low compression on the full support. For such a term bound its form by $400r\|(1-P_X)v\|\|v\|$, with $P_X=\prod_{k\in X}(1-Q_k)$. Young's inequality and $1-P_X\le\sum_{k\in X}Q_k$ then give (5) provided
$$
 \frac{2}{\lambda}\le\frac{\eta G}2,\qquad
 2e^{-r}+10^4 r^2\lambda+\frac{2(200r)^2}{\eta G}\le\eta .
$$
The first two terms in this sum are the scaled swap and the remainder respectively. These inequalities apply throughout the explicit region below for $\eta=e^{-450}$. This is how the small Ising scale is retained despite large norms on the high subspace.

## 3. Dual sectors and the order observable

Fix $F=\zeta=\pm1$. Each orientation configuration and its opposite have the same $d$ with $\sum_i d_i$ even. Use the representative with $s_1=+1$ and the normalized sum with coefficient $\zeta$ on the opposite. This identifies the sector exactly with the even bond-parity subspace, keeping $(u_i,k_i)$ unchanged.

For clarity, on a proper interval of sites an invariant operator extends locally to **all** dual bond configurations. In the orientation Pauli basis it is a sum of products of flips and diagonal factors containing an even number of $s$'s, with operator coefficients on the other labels. Pair the diagonal factors inside the interval, replacing $s_i s_j$ by the intervening product of $(-1)^{d_k}$. Flipping $s_i$ toggles $d_{i-1},d_i$ and contributes $\zeta$ if $i=1$. Use these rules in the original product order. They preserve products and adjoints locally, by the Pauli commutations, and give exactly the representative convention above on even parity. The extension commutes with bond parity term by term. The form bound (5) holds on the full extension since a vector on its bounded support can always be embedded in even parity by compensating on an unused bond. More explicitly the local term preserves local bond parity, and the compensating exterior bond can be fixed separately on either parity block.

Thus (4) has a product on-site part on the unrestricted dual chain,
$$
 D_i'=D_i/a+d_i,
$$
with unique on-site vacuum $(d,u,k)=(0,0,0)$ and gap at least one. The local trace bound $\operatorname{Tr}e^{-\tau D_i'/2}\le (1+e^{-\tau/2})^2/(1-e^{-\tau/2})$ holds for $G\ge1,r\ge2$. Apply Section 4 uniformly to $D'+s\sum_X V_X'$ for $0\le s\le1$. For sufficiently small $\eta$ there is a unique ground state with gap at least $\gamma>0$ in scaled units and
$$
                        G\langle Q_i\rangle\le C_0              \tag{6}
$$
at every site. Bond parity remains even by continuity from the vacuum. In the physical sector representation the ground state remains at $(N_\uparrow,N_\downarrow)=(L/2,L/2)$ throughout this interpolation. Indeed that joint-count projector commutes with $F$ and with the entire path restricted to even parity. At $s=0$ the cat of the two alternating configurations lies in it.

For any two sites take $S=s_i s_j$ in the rotated representation, namely the dual string of $(-1)^{d_k}$ between the two sites. It is a self-adjoint unitary. It commutes with $D'$ and with each perturbation whose bond support is entirely inside or outside the string, by local parity preservation. It also leaves every $Q_k$ unchanged. Hence in the ground state $\Psi_s$,
$$
 \gamma(1-|\langle S\rangle_s|^2)
 \ \le\ \langle S H_s S-H_s\rangle_s
 \ \le\ C_1\eta ,                                               \tag{7}
$$
by the variational gap, (5) and (6), counting only terms meeting an endpoint. The constants in Section 4 are independent of $\eta$ below its threshold. Choose $\eta$ so small that $C_1\eta/\gamma<1/4$. The expectation is real and starts at one, so it stays at least $\sqrt{3}/2$. In the rotated ground state replacing $S$ by $O_iO_j$ costs at most $2C_0/G$ by (6). Undoing the circuit changes the expectation of this physical two-site product by at most $C t/\omega_0$ in norm, since each site meets only boundedly many gates. For sufficiently small $\lambda$ this gives $\langle O_iO_j\rangle\ge1/2$ for every pair, including the trivial diagonal case with the single-occupation correction. The two sectors have the same lower bound and the observable commutes with $F$. Averaging proves $M_L\ge1/2$ for the physical half-filled ground state, using the [even-number singlet theorem of Freericks and Lieb](https://arxiv.org/abs/cond-mat/9407026).

**Gaps and fermion signs.** Let $E_*$ denote the shifted balanced minimum in physical energy units. Every reference spin vector in a different pair of counts has energy at least $E_*+a\gamma$. Indeed its two $F$ components are orthogonal to both sector ground vectors, since projection onto the balanced counts commutes with $F$. The two sector gaps apply separately and the smaller sector ground energy is $E_*$.

To compare with the physical sector with counts $(m_\uparrow,m_\downarrow)$, let $\delta_\sigma=\pi$ if its seam for species $\sigma$ differs from the reference seam and zero otherwise. Conjugate the reference Hamiltonian by the site gauge
$$
 \exp\left(i\sum_{j,\sigma}\frac{j\delta_\sigma}{L}n_{j\sigma}\right).
$$
Every oriented forward hop of the resulting Hamiltonian equals the physical forward hop times $e^{i\delta_\sigma/L}$, including the last bond because $e^{-i\delta_\sigma}$ corrects the seam sign. All other terms are unchanged. A real ground vector for the physical sector exists by compact resolvent and reality, including at degeneracy. Testing the gauged reference Hamiltonian on it cancels the sine term exactly. The total cost is at most $4tL(1-\cos(\pi/L))\le 2\pi^2 t/L$. The gauge preserves counts, hence for every other pair of counts the physical **shifted** ground energy is bounded below by
$$
                  E_*+a\gamma-2\pi^2 t/L .
$$
In particular the physical half-filled ground state is balanced for sufficiently large $L$, even without invoking the singlet result. For $\Delta_s$ take $(L/2+1,L/2-1)$, and for $\Delta_c$ minimize over all counts with total $L+2$ and $L-2$ respectively. Upon undoing the linear shifts the bounds are
$$
 \Delta_s(L)\ge a\gamma-2\pi^2t/L,\qquad
 \Delta_c(L)\ge 2a\gamma-4\pi^2t/L .
$$

## 4. Uniform product-state estimate with seams

Here are details to justify the gap and local estimates used above. Work on any finite ring of sufficiently large size. Let $D'=\sum D'_i$ be nonnegative diagonal with unique product vacuum, on-site gaps at least one, and the displayed one-site trace bound of Section 3. Assume $D'_i\ge G Q_i$ with $Q_i$ commuting diagonal projections annihilating the vacuum. Assume bounded self-adjoint perturbation terms of fixed range and bounded incidence, without a translation hypothesis, satisfying (5). Their individual norms may be large. The following argument gives constants $\eta_*,\gamma,C_0$ depending only on those support bounds and the trace bound, valid for every $\eta\le\eta_*$. We give it first for finite on-site cutoffs, retaining the vacuum and using the corresponding diagonal projections.

Introduce an optional complex probe $zGQ_j$ at one site with $|z|\le1/4$. Write $\mathcal D=D'+zGQ_j$ and choose a fixed slab duration $\tau$ large. In one time slab expand the operator
$\exp[-\tau(\mathcal D+\sum_X V_X')]$
by subsets of **labels** of interaction terms, treating distinct terms on the same support as distinct. The coefficient for a subset $A$ is the inclusion-exclusion difference
$$
 \sum_{B\subseteq A}(-1)^{|A|-|B|}
 \exp[-\tau(\mathcal D+\sum_{X\in B} V'_X)] .
$$
Summing all these differences recovers the desired operator. A factor $s\in[0,1]$ on the terms is absorbed into $V'$ throughout. Connect labels if their supports intersect. Each component $C$ of $A$ gives an operator on its union of sites, with free factors on all uncovered sites. This factorization follows from disjoint supports and expansion of the differences.

**Trace-norm control.** For a component of $m$ labels its difference operator on its support has trace norm at most
$$
                 \left(\frac{K^p e^{\tau R\eta}}{R-1}\right)^m,   \tag{8}
$$
where $p$ bounds the number of sites in one support, $K$ bounds $\operatorname{Tr}\exp(-\tau D'_i/2)$, and $R>1$ will be large. Indeed give each interaction its own complex coefficient of modulus at most $R$. The Hermitian part of the resulting local Hamiltonian is bounded below by $D'/2-Rm\eta$ on its support if $R\eta$ times the maximal incidence is at most $1/4$, by (5) and the probe allowance. For any finite matrix $A+iB$ with $A,B$ Hermitian,
$$
 \|\exp[-\tau(A+iB)]\|_1\le\operatorname{Tr}\exp(-\tau A)
$$
by the product formula with unitary imaginary factors and Schatten Hölder with exponent equal to the number of factors. Eigenvalue monotonicity therefore bounds the trace norm by $K^{pm} e^{\tau Rm\eta}$. Only Taylor monomials with every coefficient occurring to positive power survive inclusion-exclusion. Multivariable Cauchy bounds and geometric summation give (8). On an uncovered site split the free exponential into its vacuum projector and the remainder. The remainder has trace norm at most $K e^{-\tau/4}$ by the probe bound and on-site gap.

**Space-time expansion.** In $\operatorname{Tr}e^{-n\tau H(z)}$ stack $n$ slabs cyclically, $n\ge4$. Use vertices $(x,t)$ for sites and time slabs with edges between nearest times at the same site and between sites in the same slab at distance no larger than a fixed support diameter (at least one). A vertex is occupied if covered by a selected interaction or free remainder. Every other factor is an on-site vacuum projector. A connected component of the occupied vertices, with its chosen labels, is a polymer. Components separated by at least one unoccupied vertex along a time line factor exactly because a vacuum projector splits that contraction into two vacuum matrix elements. More explicitly, in each occupied run on a site line insert the vacuum vector at the two exterior ends unless the run winds through all times, when the trace closes it. Thus contractions multiply over components. Bounding each polymer by the product of its slab trace norms is valid by putting vacuum projectors everywhere else and applying the trace inequality to the resulting product. Unoccupied sites have trace norm one.

After summing decorations the activity of a connected vertex set $C$ is bounded by $\epsilon^{|C|}$ with $\epsilon$ arbitrarily small. Indeed the number of choices of interaction labels and free remainders is bounded by $K_1^{|C|}$ by bounded incidence. At least $|C|/p$ labels or remainders are required to cover the vertices. First choose $\tau$ large for the free remainder, then $R$ large for (8), then $\eta_*$ small satisfying the preceding form and exponential bounds. All choices are independent of the cutoff, $G$, the probe and the volume. The resulting partition function is a sum over collections of disjoint nonadjacent connected sets with these activities and empty term one.

**Logarithm and time dependence.** Multiply each activity by $w^{|C|}$ for $|w|\le2$. If the space-time graph has degree bounded by $d$, the partition function on any allowed vertex subset $S$ divided by that on $S\setminus\{v\}$ differs from one in modulus of the difference by at most
$$
       \sum_{k\ge1} d^{2(k-1)}(2\epsilon)^k 2^{(d+1)k}<1/2 .
$$
To see this induct on the allowed size, summing over the occupied component of $v$ and removing its closed neighborhood. Each smaller deletion costs a ratio at most two. Connected sets of size $k$ through $v$ are counted from above by walks tracing a spanning tree. Decrease $\epsilon$ as needed. Therefore the analytic logarithm starting at zero is bounded by $C n L$ on the disk by summing logarithms of the ratios.

At $z=0$ denote the coefficient of $w^k$ in this logarithm by $c_{k,n}$. It is at most $C nL 2^{-k}$ in modulus, and $c_{k,n}/n$ is independent of $n$ when $n>2k+2$. For the latter assertion first assign a separate formal activity to each polymer. A monomial in the logarithm vanishes if its polymers split into two compatible groups, since after setting all other activities to zero the partition function factors. Thus the contributing union is connected and has at most $k$ vertices, counting repetitions in the degree. It fits within $k$ consecutive times and has a unique first time after the long empty arc on the time circle. Once that time is fixed, activities, compatibility and coefficients are independent of $n$, with vacuum endpoints on every occupied time line. There are $n$ choices of the first time. Summing the tail of the coefficient bounds at $w=1$ now gives
$$
             \log\operatorname{Tr}e^{-n\tau H(0)}
                      = n f_L+O(n L\,2^{-n/2}).
$$
For fixed finite volume and cutoff compare the real part of this identity to the eigenvalue expansion as $n\to\infty$. The linear coefficient is minus $\tau$ times the ground energy. A nonzero constant from ground degeneracy is excluded. The first excitation term then implies gap at least $\gamma=(\log 2)/(2\tau)$.

To get (6), compare the logarithms at probe $z$ and zero at $w=1$. Deleting the entire column of the probe site leaves the same restricted partition function for both probes since the free vacuum projector is unchanged. The logarithmic difference is bounded by $C n$ on the probe disk by the deletion ratios. Cauchy's derivative estimate at zero gives $\tau n G\langle Q_j\rangle_{n\tau}\le C' n$ by cyclicity of the trace. Take $n\to\infty$ to get (6).

Finally remove the on-site cutoffs in the **dual product problem**, after the exact rotation. At fixed volume the unbounded diagonal operator has compact resolvent and the total perturbation is bounded. Product number cutoffs exhaust a form core, so the lowest two eigenvalues of the compressions converge by min–max, and the uniform gap persists. Their ground projections converge by the variational gap estimate, and the bounded-observable inequality (6) passes to the limit. Ground projections along the path are continuous since the perturbation is norm bounded at fixed volume, with the gap uniform. This completes the product estimate and the proof of (1).

## 5. Explicit choices and the order of limits

Here is one deliberately conservative set of constants. Use even $L\ge24$ so the above supports and their extensions are proper intervals. The original term at bond $(i,i+1)$ fits on $[i-2,i+3]$. Its dual extension fits on $[i-3,i+3]$, including the auxiliary labels. Keep this whole assigned support even if the term acts trivially on a subset. Thus $p=8$ bounds both support size and number of labels meeting a vertex. Use spatial edges out to distance eight, so $d\le18$ including the two time neighbors. Choose
$$
 \tau=2000,\qquad R=e^{420},\qquad \eta_*=e^{-450}.
$$
Then $K\le2$, $8R\eta_*<1/4$, and both (8) per label and the free remainder bound are below $e^{-400}$. There are at most $2^{9|C|}$ decorations of $C$ by choosing subsets of the incident labels and the free remainders. Since at least $|C|/8$ factors are needed, $\epsilon=e^{-40}$ suffices, and the deletion series is below $1/2$. The absolute value of the logarithm of each deletion ratio is at most $\log 2$. The probe logarithm difference is at most $2n\log2$, giving $C_0=8\log 2/\tau<1$. The gap is $\gamma=(\log 2)/4000$. In (7) at most 32 assigned supports can straddle a string endpoint, and each difference is at most $2\eta(1+8C_0)$ by (5). Thus $C_1=576$ works and $C_1\eta_*/\gamma<1/4$.

Now set $500<r<501$ and $0<\lambda<e^{-500}$. With $\eta=\eta_*$, the inequalities after (5) follow from $G\ge1/(2r\lambda^2)$. For instance the three summands divided by $\eta_*$ are bounded by $2e^{-50}$, $10^4\cdot501^2 e^{-50}$ and $4\cdot 200^2\cdot501^3 e^{-100}$ respectively. In undoing the circuit at most four first-layer and four second-layer gates need be counted for $O_i O_j$ (indeed two then at most four suffice). Each costs at most $2\|S_e\|\le 8t/\omega_0$ by integration and unitarity. Thus $\sqrt3/2-2C_0/G-64t/\omega_0>1/2$. These are extreme ratios and are intended solely as a nonempty parameter region. The parameters are held **fixed** before sending $L$ to infinity. In particular the length threshold in the seam comparison can be very large.

### Size splitting of the two symmetry sectors

The same expansion yields an exponentially small energy difference between the two reference sector minima. In the two dual representations the sign $\zeta$ multiplies only flips of the first orientation. Conjugating the negative-sector dual representation by $\prod_{i=1}^{m-1}(-1)^{d_i}$ moves this minus sign to flips of orientation $m$. Indeed the two toggled bonds of a site cross this interval boundary precisely for sites 1 and $m$ when $m\ne1$, and $m=1$ needs no transformation. All diagonal operators and vacuum projectors are fixed. The argument is valid with the full unexpanded rotated local terms, since it is a statement about their orientation Pauli expansion.

For a polymer with fewer than $L$ occupied space-time vertices there is a site $m$ whose column is unused. Every selected label avoids $m$ in its assigned support. After moving the sign to $m$ all the selected operators therefore agree with the positive-sector ones. The trace and the free projections are invariant under this conjugation. Thus this polymer has identical activity in both representations, also at any product cutoff. The coefficients of the logarithms through degree $L-1$ coincide. The Cauchy tail bound gives a difference of at most $C n L 2^{-L}$ in their log traces at $w=1$. Divide by $n\tau$ and send $n\to\infty$, then remove the cutoffs, to obtain in original energy units
$$
                     |E_+-E_-|\le C a L 2^{-L}.
$$
Both states lie in the balanced physical sector. The bound separates a small internal splitting from the strictly positive spin and pair gaps.

## Checks and boundaries

Run `python -I -B check.py` with NumPy and SciPy. [Output](output.txt) compares the virtual-hopping integrals with the independent Poisson series, verifies the two bond-parity representations and checks the distributed flux cost. It also tests the constants in Section 5, bounds from both choices of the fermion sign, and a two-label inclusion-exclusion calculation on four time slabs. The proof concerns the original site-phonon Hamiltonian at finite parameters. It does not use an effective-model extrapolation toward the antiadiabatic edge. No estimate here implies the absence of order elsewhere.
