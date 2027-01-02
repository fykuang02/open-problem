# A charge-ordered three-dimensional pump with a half-quantized mixed flux difference

## Result and normalization

I consider the **physical-space pump** of [Petrides, Price and Zilberberg, Eqs. (38)–(39)](https://arxiv.org/pdf/1804.01871) with anisotropic hopping between the original physical and synthetic directions. I separate the physical hopping $t$ from the cosine amplitude one (synthetic hopping $1/2$). The construction is unprojected. It uses hard-core bosons and an additional, engineered, translation-invariant finite-range two-body repulsion. It gives an example in the dimensionally reduced family, without requiring conservation of any synthetic momentum by a six-dimensional interaction.

Here are the exact results for all sufficiently small **fixed** $t>0$, uniformly on large three-tori of bounded aspect ratio.

* At one particle per two period cells there is a two-state cluster with splitting smaller than any inverse power of the linear size and spectral gap above it at least $c t$, throughout the full three-phase torus and for arbitrary boundary twists. At the base frequencies there is one lowest-band orbital per cell.
* The ensemble and twist averaged adiabatic charge through an $x$ section per positive $x$ phase cycle is $Q=M_y M_z/2$, where $M_i$ counts modulation periods along $i$. In particular the charge can be half-integral. At fixed physical lengths increase the numbers of $y,z$ periods independently by one, keeping one particle per two period cells. The mixed forward difference of $Q$ is **$1/2$**. Equivalently the density-type mixed coefficient of pumped charge per area with respect to the two modulation frequencies is $1/2$.
* The corresponding unwrapped transport distance per particle $L_x Q/N$ is **one modulation period**, not half a period. The half in charge per transverse cell comes from charge order. At fixed phases the ground space is locally distinguishable and deformable into two product configurations by a gapped path.

This illustrates a distinction when interpreting fractional pump measurements. The mixed difference is a **density response at fixed filling per well**. Each of the four experiments uses its own particle number. It is not a fixed-particle-number many-body invariant of the six-dimensional torus. See [Wang and Zhang](https://arxiv.org/abs/1308.4900) for higher-dimensional flux formulas and [Grusdt and Höning](https://arxiv.org/abs/1409.2256) for thin-torus ladder physics. The [soliton pump](https://doi.org/10.1093/nsr/nwag007) concerns different states.

## Hamiltonian

Lattice spacing and unit charge are one. Use periodic integer lengths $L_i$ and $M_i$ periods. Take $q=16$, $M_x$ even, $P_x=L_x/M_x=q$ and $P_i=L_i/M_i\in[15.99,16.01]$ for $i=y,z$. For the base pump both are $q$. At each site $r$ the one-body energy is
$$
 U_r=\sum_i [1-\cos(2\pi r_i/P_i-\varphi_i)] .
$$
Use nearest-neighbor hopping $-t$ with Peierls phases $\theta_i/L_i$ for positive steps. For every unordered pair of distinct sites add energy $n_r n_{r'}$ if, modulo the torus, their displacement has sup distance at most **4** from any of the vectors
$$
 0,\qquad \pm q e_x,\qquad \pm q(e_x+e_y),\qquad \pm q(e_x+e_z).
$$
The range and interaction are independent of size, phases and frequencies in the given range. The occupation number at a site is 0 or 1. Write $V_c=M_xM_yM_z$ and $N=V_c/2$. Each well is centered at the product of real positions $P_i(j_i+\varphi_i/(2\pi))$, with period labels $j_i$ taken cyclically modulo $M_i$.

We will deform the hopping to a smooth, disconnected pump. For each coordinate, when a center has fractional part $s\in[0,1)$, give its floor-to-ceiling bond multiplier $\xi(s)$, equal to one for $0.2\le s\le0.8$, zero outside $(0.1,0.9)$, smoothly interpolating in between and taking values in $[0,1]$. All other bonds in that coordinate have multiplier zero. This prescription applies at every transverse position. Interpolate linearly from the original multipliers one. Translation by $q$ in $x$ is always a symmetry in the uniform twist gauge.

## Active sites and the uniform elementary gap

At **each fixed parameter value** use both floor and ceiling in a coordinate if $0.2\le s\le0.8$ and otherwise just the nearest integer. Their Cartesian products are the active boxes, each of at most eight sites. The choices in this proof need not be continuous. Group all other sites into cells by their closest real well in each coordinate, with a uniform tie convention. Call sites outside the active boxes passive. Cell diameters and the number of microscopic sites per cell are bounded independently of size.

Let $u_x$ be the minimum on-site cost in the $x$ coordinate and use chemical potential $\mu=u_x+0.042$ for the gap proof. It is constant across $x$ and may depend on phase. In the final fixed-number problem it contributes only a scalar. The following margins follow directly from cosine monotonicity.

1. In every active box the lowest one-particle energy $e_j$ is at most $u_x+2[1-\cos(\pi/15.99)]<\mu-0.003$; the nearest site is a trial vector. It is at least $u_x-3t$. The box problem separates into singles and dimers. Each active dimer has hopping modulus $t$ and splitting at least $2t$. Its lowest orbital is unique.
2. Any passive site has energy at least $u_x+0.045$. A passive $y$ or $z$ coordinate has distance at least $0.8$ to every center. A passive $x$ coordinate has either distance at least $0.8$ while the nearest active minimum has distance at most $0.2$, or distance at least $1.2$ against a minimum within $0.5$.
3. An active-to-passive hopping bond changes only one coordinate. The on-site energy increase is at least $0.02$: compare distances $0.8$ and $0.2$ in the single case, $1.2$ and $0.8$ in the dimer case. Both endpoints have **the same interaction** with any third active site. Indeed for the active boxes and their one-step neighbors, the displacement to a third active site differs from the vector of nominal cell separations by at most $1.8+0.8+0.01$ in each adjacent coordinate. The separation between distinct nominal multiples is 16. A cell separation of two periods or more in a coordinate cannot enter any allowed block of displacements.

The graph on period labels has the three undirected generators $e_x,e_x+e_y,e_x+e_z$. It is connected and bipartite, with color the parity of $j_x$. Among active sites the interaction is exactly one per intra-box pair and one per pair across a graph edge.

## Removing transitions to passive sites

Here and below a local strength bound $b$ means that at any cell the sum of the norms of interaction terms touching it is at most $b$, with constants independent of volume and parameters. The estimates for remainders also hold with an exponential weight in diameter for small enough $t$.

Conjugate by $e^S$ with $S$ antihermitian, a sum over active-passive hops of local strength $O(t)$. For a hop $T_{pa}$ from active to passive, **including its coefficient**, put $(T_{pa}-T_{pa}^\dagger)/(U_p-U_a)$ in $S$. Its commutator with the on-site energy cancels the corresponding hopping pair. The chemical term commutes. Retain
$$
 H_b=H_{\rm diag}+T_{aa}+T_{pp}+[S,H_{\rm int}],
 \qquad e^S(H-\mu\hat N)e^{-S}=H_b+E,\qquad \|E\|_{\rm loc}=O(t^2).
$$
Here $H_{\rm diag}$ includes all on-site energies, chemical and pair terms. The remainder estimate follows by the exponential series of nested commutators. At order $k$ each new bond must touch the accumulated support, which has size at most a constant times $k+1$. For a chosen initial term the bound is $C(C' t)^k k!$ before the factorial denominator, with an extra $O(t)$ for initial hopping. The original center must be within $O(k+1)$ of a specified final cell, costing only a cubic polynomial. Terms with one commutator against hopping or at least two against diagonal terms thus satisfy the asserted bound.

In $[S,H_{\rm int}]$ the interaction of the two endpoints commutes with their exchange. All third active sites cancel by property 3. Every surviving term contains a passive **spectator occupation** times an exchange on other sites. Hence its expectation in absolute value is bounded by a constant times $t$ times the spectator occupation expectation. Summing, and using the pair occupation bound on passive-passive hopping, the last two passive terms in $H_b$ are bounded as forms by $C t$ times the total passive occupation. Both annihilate the passive vacuum.

## Two configurations and a local defect estimate

With no passive particles, choose in each cell the vacuum or the single-particle lowest orbital. Filling every other $x$ layer gives two exact eigenvectors $\Omega_\pm$ of $H_b$. We show that these are its only ground states. In each cell mark as invalid a passive occupation, two or more active particles, or a nonminimal one-particle orbital. Let $D$ sum the invalid-cell projectors and edge projectors that fail to join opposite valid choices. These tests commute. The joint kernel is exactly the two configurations.

Write $n_j$ for active count and $w_j=\mu-e_j$. For small $t$, $0.003\le w_j<0.05$ and $w_j$ is constant along an $x$ row. On the active hard-core Fock space the one-body part in a box costs at least $-w_j n_j$, by compression from unrestricted bosons, plus $2t$ on the excited single-particle projector. Passive particles cost at least $0.003-Ct$ apiece. Drop other nonnegative interactions involving passive sites. The remaining counting energy relative to the stripe value is
$$
 \sum_j \binom{n_j}2+
 \sum_{i\sim j} n_i n_j-
 \frac12\sum_{j}w_j(n_j+n_{j+e_x}-1).
$$
For an $x$ edge with integer counts $m,n$, $(m+n-1)_+\le mn+\binom m2+\binom n2$. Thus positive terms pay this last subtraction with at least half the pair penalties left. Each empty-empty $x$ edge earns at least $0.003/2$. The number of empty-empty edges in either other generator family is at most the number of empty-empty $x$ edges plus its own occupied-occupied edges. Indeed in each family the difference of the two counts is $V_c-2\sum_j{\bf1}_{n_j>0}$. Invalid cells affect at most six edges each. This proves
$$
 H_b-E_b\ge c_0 t D
$$
with a fixed $c_0>0$, where $E_b$ is the common stripe energy.

## Uniform stability, including translation breaking

I give details since an extensive norm error would give no thermodynamic conclusion. Divide the Hamiltonian by $t$ and use the auxiliary path $(H_b+u E)/t$, $0\le u\le1$. Its derivative is a sum of exponentially local terms $A_\alpha$ of local strength $O(t)$. The only large terms in the generator of time evolution are diagonal commuting interactions of bounded range. Passing to their interaction picture spreads each remaining term by at most a fixed distance, since only diagonal terms meeting its initial support act. Thus the Lieb–Robinson constants can be taken independent of $t$. In particular the evolved terms can be truncated to a radius $r$ neighborhood at cost $C|X|\|A\|\exp(v|s|-c r)$ at time $s$ for initial support $X$ (enlarge $C$ for small $r$). One obtains this form by the commutator expansion along overlapping interaction paths with the time integrations bounded by $|s|^k/k!$, summing endpoint sites outside the neighborhood and averaging their unitary rotations. The same argument with a summable convolution weight $(1+r)^{-p}$, $p>3$, works for polynomial tails, with power reduced in summing endpoints.

Bootstrap a width below $c_0/4$ for the two lowest states and gap above them greater than $c_0/2$. Initially these hold. Use the filtered spectral flow technique of [Bachmann, Michalakis, Nachtergaele and Sims](https://arxiv.org/abs/1102.0842). For precision write $\mathcal H$ for the scaled Hamiltonian, $\tau_s$ for its Heisenberg evolution, and take a real even Schwartz function $w$ with smooth Fourier transform $\widehat w(\omega)=\int w(s)e^{i\omega s}\,ds$ equal to one near zero and supported in $(-c_0/2,c_0/2)$. Let $W$ have distributional derivative $\delta_0-w$, with both tails vanishing. Set
$$
 D_u=\int W(s)\tau_s(\partial_u\mathcal H)\,ds,\qquad U'=i D_u U,\qquad U(0)=1 .
$$
Integration by parts gives the exact identity
$$
 \frac{d}{du}(U^\dagger\mathcal H U)
 =\sum_\alpha B_\alpha,\qquad
 B_\alpha=U^\dagger\int w(s)\tau_s(A_\alpha)\,ds\,U .
$$
Every filtered summand before conjugation has zero matrix elements between the two-state cluster and its complement. In particular $U$ transports the cluster projector: differentiating the spectral projection in the moving frame gives zero by this off-block property of the derivative. Thus **each** $B_\alpha$ preserves the original two-dimensional subspace.

The $B_\alpha$ remain quasi-local with strength $O(t)$ and tails faster than any power, uniformly through this bootstrap interval. To spell out the estimate, for each filter split the integral at $|s|=c r/(2v)$ and use the preceding truncation bound inside and the integrable fast tail outside. Decompose by differences of successive truncations. This gives a generator $D_u$ with all polynomial moments of interaction diameter summable per cell, since balls grow cubically. Apply the polynomial version of the propagation estimate over the bounded $u$ interval for conjugation by $U$ with any desired power. Initial term sizes and neighborhood sums cost only polynomial factors, absorbed by the initial exponential weight and the arbitrary choice of tail power. Split each $B_\alpha$ equally among the cells in the original support of $A_\alpha$ and group by that anchoring cell, covariantly under $x$ translations, to obtain self-adjoint terms $B_i$ preserving the subspace, with truncations $B_{i,r}$ to cell balls satisfying for every $p$
$$
 \|B_i\|\le Ct,\quad \|B_i-B_{i,r}\|\le C_p t(1+r)^{-p}.
$$

Here is the step that allows two locally distinguishable states. Let $P_{i,r}$ project onto the two perfect alternating patterns on the ball (graph distance, $r\ge1$). Up to a quarter of the shortest period the off-diagonal matrix element of $B_i$ between $\Omega_+$ and $\Omega_-$ is smaller than every inverse size power times $O(t)$, because a local truncation cannot connect them. As $B_i$ preserves their span, $B_{i,r}$ acts on each local pattern as its global diagonal expectation $b_i^\pm$ up to $C_p t(1+r)^{-p}$ in vector norm. This follows by tensoring the local pattern with the corresponding perfect exterior. Let $Z_i$ be $+1$ on the valid occupied local orbital, $-1$ on vacuum and zero on invalid states. Subtract
$$
 a_i+b_i Z_i,\qquad a_i=(b_i^++b_i^-)/2,
$$
choosing $b_i$ by the two pattern values. Translation by one cell in $x$ interchanges patterns and hence $b_i$ is constant along each $x$ row. Thus the sum of $b_i Z_i$ can be written as the sum of $b_i(Z_i+Z_{i+e_x})/2$, relatively bounded by $CtD$ in absolute form.

For the residual after subtraction use the truncation compressed on both sides by $1-P_{i,r}$. This changes the truncation by at most $C_p t(1+r)^{-p}$. Telescope these compressed operators over radii up to a quarter period. Each difference annihilates the larger ball's perfect patterns and is bounded in absolute form by its norm times the sum of the defect projectors inside the ball, since the ball is connected and all the tests commute. Summing over anchors costs $O((1+r)^3)$. The discarded final tails total at most $C_p t V_c L^{-p}$ where $L=\min M_i$. Thus, apart from a scalar shift, the integrated derivative is bounded above and below by
$$
 \pm(Ct D+C_p t V_c L^{-p}).
$$
The min-max principle and $H_b-E_b\ge c_0tD$ improve both bootstrap margins for sufficiently small fixed $t$ and sufficiently large comparable periods, uniformly in the pump, homotopy and twists. Continuity closes the argument. The cluster remains in the same number sector by number conservation. The rotated local order witnesses stay local up to fast tails, and differ from the original bounded local witnesses by $O(t)$ since both the hopping rotation and the scaled spectral flow have generators of local strength $O(t)$ over bounded parameter intervals. In particular a cell's active occupancy distinguishes the branches. The proof uses no assumption of topological local indistinguishability.

At base frequencies the one-particle Hamiltonian itself has an isolated lowest band: the same active-passive rotation without interactions gives an $O(t^2)$ one-particle norm error, a uniform separation from passive sites, and identical active boxes with first splitting at least $2t$ whenever a second orbital is present. Hence there are exactly $V_c$ lowest-band states. The two-body coupling need not be small compared to this band gap. Away from base frequencies the mixed difference uses the number of geometric wells, without assuming a one-particle band gap persists there.

## Computing the mixed difference

At the disconnected end of the hopping interpolation the actual occupied boxes follow each well continuously. During a switch there are at most two sites per axis, even through the smooth taper of the multiplier. Within that larger box all pairs interact identically as specified above. With no active-passive hopping for this **larger** choice of boxes, the product states are exact. The counting argument still holds, because all omitted sites are at least as costly as before and the taper only weakens hopping far from degeneracy. More precisely the third and other omitted sites stay passive, the lowest orbital remains within $3t$ of the nearest-site energy and a weakened dimer has an on-site difference bounded below independently of $t$. Off-box passive clusters cannot lower the ground energy. At a zero multiplier the wavefunction reduces to the nearer site along that axis. One can remove all residual disjoint hoppings at any fixed phase while turning on the corresponding orbital polarization (select a nonzero local field along the existing two-site splitting and rotate it to a site bias); equivalently the two product states across disjoint boxes are already charge crystals after a depth-one number-conserving change of orbital basis.

Define the geometric pumped charge by the trace first Chern number of the two-state bundle on $(\theta_x,\varphi_x)$ divided by its rank. This is the mixed-state, twist-averaged convention, in units where a particle traversing one circumference in the positive direction counts as $+1$. One can evaluate it in a seam gauge, with twist $e^{i\theta_x}$ on forward seam hops only. The uniform gauge is related by onsite rotations with the corresponding large-gauge gluing at $2\pi$. For a local orthonormal frame $\Psi$ use $A=i\operatorname{Tr}\Psi^\dagger d\Psi$. With forward seam current $J_{\rm seam}=-\partial_{\theta_x}H$ the ensemble charge is
$
 Q=\frac{1}{4\pi}\int_{[0,2\pi]^2}(\partial_{\theta_x}A_{\varphi_x}-\partial_{\varphi_x}A_{\theta_x})\,d\theta_x\,d\varphi_x.
$
Indeed the trace form of adiabatic response gives this curvature term for equal weights, while the equilibrium term is a twist derivative of the cluster energy sum and integrates to zero. Set the transverse twists to zero for the calculation by continuity of the integer Chern number and the uniform gap. During the disconnected cycle use real positive dimer components except for the phase $e^{i\theta_x}$ on the forward part of any box spanning that seam. The Berry connection along $\varphi_x$ then vanishes in this frame, and passage across the seam transfers one factor $e^{i\theta_x}$ to that orbital. Start at integer centers. After one cycle each well moves by one period, so the two patterns interchange. In their determinant the permutation is constant and the number of seam passages summed over the two patterns equals $M_y M_z$, one per transverse well. The transition function has winding $M_y M_z$. Each seam factor changes the trace connection at the end of the cycle by $-d\theta_x$, contributing positively in the displayed convention. The trace Chern number is invariant under the gapped hopping homotopy. Thus
$$
 Q=M_y M_z/2,\quad Q/(L_y L_z)=\tfrac12 P_y^{-1}P_z^{-1},\quad
 Q_{11}-Q_{10}-Q_{01}+Q_{00}=\tfrac12,
$$
where subscripts denote the two independent unit increases in $M_y,M_z$ from the base. For large enough lengths the four settings lie in the proven frequency interval. In contrast $L_x Q/N=q$. The result does not assert adiabatic quantization in a single arbitrarily chosen finite-volume eigenstate at a fixed twist.

**Limits.** This is a charge-order mechanism for the anisotropic three-dimensional pump. It does not establish fractionalization for weak repulsion within an exactly projected band, for the isotropic hopping choice in Eq. (38), or for a six-dimensional system with finite-range interactions in all six coordinates. Intrinsic six-dimensional ground-state degeneracy, elementary charges, and edge modes remain open.

## Research record

[PC-4404](https://openrsi.foundation/openrsi-physics/commons/p/PC-004404/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Verifies elementary margins, cell displacement guards, the stripe graph and the mixed charge count. Two finite Harper grids independently check the winding convention. Uniformity in size is proved in the manuscript.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
