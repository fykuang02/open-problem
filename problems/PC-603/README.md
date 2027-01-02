# Direct exchange can stabilize a dispersive orbital projection with the whole Coulomb tensor

## What is proved

Consider a cubic array of fixed unit positive nuclei, one spin-$1/2$ electron per nucleus on average, and the usual kinetic and Coulomb energies. I construct a **designed one-orbital Galerkin subspace** for which all ground states of the compressed problem have saturated total spin, uniformly in size. The kinetic band has positive width, the orbitals overlap and all electron-electron Coulomb integrals in the subspace are retained, including interactions between different bond transition densities. For an open cube of side $L$ and small orbital overlap parameter $\epsilon$ the first excitation above the spin multiplet has gap of order $\epsilon^4/L^2$.

This is a partial result on the mechanism in PC-603. The orbitals are prescribed, with constructive control over their cores, overlap, and hopping. I do not show that a given material, or the low-energy subspace of the unprojected electron problem for these nuclei, realizes this geometry. No claim is made at positive temperature.

**Relation to previous results.** For ferromagnetism in dispersive Hubbard bands see [Tasaki](https://arxiv.org/abs/cond-mat/9509063), [his survey](https://arxiv.org/abs/1901.02617) and [Kitamura et al.](https://arxiv.org/abs/2603.01922). For the extended Hubbard exchange mechanism see [Kollar, Strack and Vollhardt](https://arxiv.org/abs/cond-mat/9511060). Here the exchange, direct, pair hopping and mixed matrix elements are tied to a single bare Coulomb form, with no truncation by distance. The proof uses local tests on that form and deals with the extra one-body terms produced by normal ordering. [#7066](https://github.com/OpenRSI-Foundation/physics-commons/issues/7066) concerns planar jellium and [#7198](https://github.com/OpenRSI-Foundation/physics-commons/issues/7198) a hard-core fluid. Neither is the solid considered here.

## 1. An explicit family

Take sites $i\in\{1,\ldots,L\}^3$, $M=L^3$ and $M$ electrons. In units where kinetic energy is $-\Delta/2$ and Coulomb repulsion is $|x-y|^{-1}$ include the potential $-\sum_i |x-i|^{-1}$. The constant nuclear energy can be omitted. Project all particles to real orthonormal orbitals $w_i$ tensored with spin.

Use a smooth normalized radial core $\phi$ supported within radius $1/32$ and two real smooth normalized radial satellite profiles $\phi_+,\phi_-$ supported within radius $1/128$. Require
$$
 0<|\kappa_+-\kappa_-|/2\le1/64,\qquad
 \kappa_\pm=\tfrac12\|\nabla\phi_\pm\|_2^2 .
$$
This nonempty open condition on the kinetic difference can be met by a small dilation of a bump with support strictly within the stated radius. At each cubic nearest-neighbor bond center, including outgoing bonds at the boundary, place six satellites at displacements $\pm e_j/16$, $j=1,2,3$, where $e_j$ are the coordinate unit vectors. Write $\phi_{j,\pm}$ for the translated profiles there. On this bond define
$$
 A=\frac1{\sqrt6}\sum_j(\phi_{j,+}+\phi_{j,-}),\qquad
 B=\frac1{\sqrt6}\sum_j(\phi_{j,+}-\phi_{j,-}).
$$
Assign $A$ to the endpoint of lower coordinate and $B$ to the other endpoint. Orbital $w_i$ has its own translated core with amplitude $\sqrt{1-6\epsilon^2}$ and its six assigned tails with amplitude $\epsilon$. A boundary tail facing an absent site is still included. All elementary bump supports are disjoint. We have $A^2=B^2$ and $\int AB=0$, so the orbitals are orthonormal by construction. Their nearest-neighbor kinetic hopping is $\epsilon^2(\kappa_+-\kappa_-)/2$ and all others vanish. In the periodic bulk extension the kinetic bandwidth is twelve times its modulus. The small kinetic difference is important in the sufficient condition below.

## 2. Neutral square and a local lower bound

Let $c_i$ denote the spinor of annihilators, $q_i=n_i-1$ and $T_{ij}=\sum_\sigma(c^\dagger_{i\sigma}c_{j\sigma}+c^\dagger_{j\sigma}c_{i\sigma})$. Define $\rho_i=w_i^2$, $\rho=\sum_i\rho_i$, and $p_e=w_i w_j$ on a present edge $e=ij$. Then the electron density minus $\rho$ is
$$
 F(x)=\sum_i \rho_i(x)q_i+\sum_e p_e(x)T_e .
$$
Use $\mathcal D(f,g)=\iint f(x)g(y)/|x-y|\,dx\,dy$. After subtracting the energy of the state with all spins up, the exact Hamiltonian is
$$
 H-E_{\rm pol}=\tfrac12\mathcal D(F,F)+\sum_i h_{ii}q_i+\sum_{i<j}h_{ij} T_{ij}, \tag{1}
$$
$$
 h_{ij}=\tfrac12\langle\nabla w_i,\nabla w_j\rangle
 +\mathcal D\left(w_i w_j,\rho-\sum_k\delta_k\right)
 -\tfrac12\sum_k\mathcal D(w_i w_k,w_k w_j).
$$
The last term subtracts the single contraction in a product of projected densities, by the fermion anticommutation rule. Expanding the neutral square gives the middle Hartree term with the displayed sign. The fully occupied spin-up state is killed by every $q_i,T_{ij}$, fixing the constant. A common diagonal shift in $h$ has no effect at this filling.

For any normalized vector let $Q=\sum_i\|q_i\psi\|^2$, $X=\sum_e\|T_e\psi\|^2$. Independently of the volume,
$$
 \tfrac12\langle\mathcal D(F,F)\rangle\ \ge\
 (12/7)Q+(32/7)\epsilon^4 X,\qquad 6\epsilon^2\le1/2.                       \tag{2}
$$
To see this, for a scalar charge $f$ with compact support take test potentials $v_\alpha$ with pairwise disjoint gradient supports. Bessel's inequality on gradients of the Coulomb potential, using $-\Delta |x|^{-1}=4\pi\delta_0$, gives
$$
 \mathcal D(\bar f,f)\ge\sum_\alpha
 \frac{|\int f v_\alpha|^2}{(4\pi)^{-1}\int|\nabla v_\alpha|^2}.
$$
Apply componentwise to $F(x)\psi$. A radial test equal to one through radius $r$ and linearly falling to zero by $2r$ has denominator $7r/3$. At each core use $r=1/32$ to extract $(1-6\epsilon^2)q_i$. On each present edge take the sum of the three positive-satellite tests minus the three negative ones at $r=1/128$. This extracts exactly $\epsilon^2 T_e$, since the two charge contributions cancel. Its denominator is $7/64$. The stated supports have disjoint interiors. This yields (2), even with the full long-range matrix of dipolar interactions between bond charges.

## 3. Bounds on the induced one-body operator

All constants here can depend on the fixed profiles but are uniform in $L$. Up to a common diagonal shift,
$$
 h_{ii}=O(\epsilon^2),\quad h_{ij}=\epsilon^2(\kappa_+-\kappa_-)/2+O(\epsilon^4)
 \ \text{on edges},\quad h_{ij}=O(\epsilon^4)
 \ \text{at graph distance two},
 \tag{3}
$$
with no terms at larger distance.

For the electrostatic part write $\rho_i-\delta_i=(\phi_i^2-\delta_i)+\epsilon^2 b_i$, with $\phi_i$ the translated core. The first part has zero potential off its core ball by spherical symmetry. The charge $b_i$ consists of the six normalized tail densities minus six core densities. It has vanishing total charge, vanishing first moment and a second-moment matrix proportional to the identity about $i$. This follows from the six symmetric bond centers, each itself supporting six equal weights with spherical profiles, regardless of differences of the internal radial variances. Off a fixed neighborhood its potential is $O(|x-i|^{-4})$: expand to second order and use harmonicity to cancel the isotropic term. This bound is summable on the cubic lattice. Within the neighborhood the smooth $b_i$ potential is bounded. Hence the Hartree term on a shared edge is $O(\epsilon^4)$, and the diagonal one differs from a common value by $O(\epsilon^2)$, allowing for the integrable nuclear singularity on its own core.

The diagonal contraction in (1) is a common self integral plus at most six terms of order $\epsilon^4$. On an edge there is no common third neighbor. The two endpoint contractions are $\mathcal D(p_e,\rho_i+\rho_j)$. The two identical spherical cores give exactly zero when paired with $p_e$ since their joint potential is inversion symmetric about the midpoint and **harmonic on every satellite ball**. Its integral against each normalized satellite density is its value at that ball's center. This argument does not require equal profiles on opposite satellites. The remaining tails cost $O(\epsilon^4)$. At distance two only shared neighbors contribute to the contraction, each with two factors of order $\epsilon^2$. This proves (3).

## 4. Energy comparison and the spin multiplet

For any pair let $\Pi$ impose single occupancy at both ends, $d_{ij}=\|(1-\Pi)\psi\|^2\le\|q_i\psi\|^2+\|q_j\psi\|^2$. Since $\Pi T_{ij}\Pi=0$ and $\|T_{ij}\|\le2$ (one unit per spin), expanding at $1-\Pi$ gives
$$
 |\langle T_{ij}\rangle|\le 2\sqrt{d_{ij}}\|T_{ij}\psi\|+2d_{ij}.
$$
On edges the sum of these bounds is at most $2\sqrt{6QX}+12Q$. For a distance-two pair choose a path $i,k,j$. Then
$$
 \|T_{ij}\psi\|\le
 2(\|T_{ik}\psi\|+\|T_{kj}\psi\|)+4\sqrt{d_{ij}} .
$$
Indeed $[T_{ik},T_{kj}]$ is the antisymmetric hop from $j$ to $i$ minus its adjoint. On $\Pi\psi$ its norm equals that of $T_{ij}\Pi\psi$ because the two directions finish in orthogonal charge sectors. Extending back to $\psi$ costs at most $4\sqrt{d_{ij}}$. Each edge is reused only a bounded number of times. The summed distance-two expectation bound is therefore $O(\sqrt{QX}+Q)$.

Since $|\langle q_i\rangle|\le\langle q_i^2\rangle$, (1)–(3) imply
$$
 \langle H-E_{\rm pol}\rangle\ \ge\
 (12/7-O(\epsilon^2))Q + (32/7)\epsilon^4 X
 -(\sqrt6/32+O(\epsilon^2))\epsilon^2\sqrt{QX}
 \ \ge Q+4\epsilon^4 X                                                         \tag{4}
$$
for all sufficiently small $\epsilon>0$, by $2\epsilon^2\sqrt{QX}\le Q+\epsilon^4 X$. Thus every ground vector is singly occupied everywhere. Within that space $T_{ij}^2=4P^{\rm singlet}_{ij}$ by two-site hopping or direct use of anticommutation. Hence each edge has symmetric spin, and connectedness implies complete spin symmetry. Conversely the entire spin-$M/2$ multiplet has the required energy by spin symmetry. In these ground states $\mathbf S_i\cdot\mathbf S_j=1/4$ for any distinct sites. The fully polarized representatives have magnetization $1/2$ per site even in the bulk limit.

The exchange splitting is explicit. Restricted as a quadratic form to singly occupied states, the excess energy is precisely
$$
 2\sum_e\mathcal D(p_e,p_e)\langle P_e^{\rm singlet}\rangle .
$$
Different edges create orthogonal charge patterns. Each coefficient is a positive constant times $\epsilon^4$. Virtual changes in charge could in principle lower the energy. Inequality (4) controls them, establishing a regime where direct exchange survives hopping without inserting a spin interaction in the microscopic Hamiltonian.

## 5. Gap scale

The lower form in (4) preserves the singly occupied space since each $T_e^2$ does, and costs at least one on its orthogonal complement. On the singly occupied space, if $\psi$ is orthogonal to the spin multiplet, then
$$
 \sum_{i<j}\langle P^{\rm singlet}_{ij}\rangle
 = M(M+2)/8-\langle\mathbf S_{\rm tot}^2\rangle/2\ge (M/2)\|\psi\|^2
$$
for unit $\psi$ (or by homogeneity multiplying the constant term by $\|\psi\|^2$). A swap of any two sites is a product of at most $6L$ edge swaps along a path changing coordinates in a fixed order, returning along it except for the last step. For each pair, telescope the difference of this product from identity. By unitarity and Cauchy–Schwarz the squared difference on $\psi$ is at most $6L$ times the sum of the individual squared differences. Each squared difference is four times the singlet weight. An edge is used by at most $2L^4$ of the steps across all paths: the two endpoint coordinates in its axial direction are free, and in each other direction only one endpoint coordinate is free. This proves an edge singlet sum lower bound of order $L^{-2}$.

For an upper trial put one down spin in a superposition with coefficients proportional to $\cos(\pi(x-1/2)/L)$, $x=1,\ldots,L$, constant in the other coordinates. Its sum is zero and it is orthogonal to the multiplet. Each bond's singlet weight is half the squared difference of normalized coefficients, so the bond sum is $1-\cos(\pi/L)$. The restricted exchange formula now gives the matching upper order. The vanishing gap is compatible with exact saturation. It does not imply order at positive temperature.

## Research record

[PC-603](https://openrsi.foundation/openrsi-physics/commons/p/PC-000603/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy integrates the radial bump profile, builds all Coulomb integrals on a four-site plaquette and compares direct normal ordering with the neutral square. It tests the local lower bound, a mixed bond matrix element and the spin-zero-projection excitation gap. A plaquette does not test the bulk limit.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
