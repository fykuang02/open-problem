# H11 · Audit of the −0.811800 argument and its extensions

The [earlier estimate](AFFINE.md) is valid with the H13 intermediate inequality identified below. Two points matter. The interior rectangle need not have density $7/8$, and the products of tile states used to compare energies need not themselves be grand-canonical ground states. This note specifies why neither issue introduces an assumption. The strengthened proof in [WEIGHTED.md](WEIGHTED.md) uses the same input. It does not use the two H3 trial energies in the historical baseline.

## 1. Which H13 inequality is needed?

The reference is the official [H13-energy-lower source](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower) at revision `a1992a2d6795ab26172d34e8d69c8484cf523824`. The copy of [Solution.lean](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean) inspected here has 7,122,195 bytes, Git blob `f20d7d0a7735830e342eff21f7fd65b3b5f4aaa0` and SHA-256 `a82c8aafe172f141a2055c7f58aba2de6e5e276825a862bdf51a088328538559`. This is a source-level mathematical audit. The Lean build and its large certificates have not been rerun here.

* [Hubbard.lean, lines 28–33](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Hubbard.lean#L28-L33) and Solution.lean lines 243, 647–654, 686 and 704–715 give compatible sides $4(m+1)$, real vectors indexed by occupations, the grand Hamiltonian $H-\mu N$, and the volume normalization. The two spin contributions count the on-site term as $8$ times the double occupation. The four undirected hopping contributions per site counting both spins, with both orientations, give the coefficient $-8$ for a symmetric real one-hop expectation.
* Lines 69–85 define the symmetric functional. Lines 1518–1524 display the input to the fixed-density theorem. Crucially, in lines 11401–11480 the proof of `v2_main` takes an **arbitrary** functional satisfying those ground-state hypotheses. In particular it uses sector positivity at 11429–11430, the residual estimate at 11444–11462 and division by the positive scale at 11464–11480. The specialization at 23764–23768 gives $L=576460752303423488$, $M=1041466727786596844$, $\kappa=0$, $A=162613/200000$. With $\mu=(2M-\kappa)/(2L)$ and $\rho=7/8$ this proves
$$
 -8\omega(\mathrm{hopWord})+8\omega(\mathrm{dblWord})-2\mu\omega(\mathrm{numWord})
 \ge -A-\mu\rho.
$$
The density in the left side is free. The number $\rho$ occurs in a constant on the right. Merely citing the final fixed-density theorem would not justify an inequality for every particle count at this specified slope.

## 2. From the functional to an arbitrary finite rectangle

Suppose $H_R-\mu N_R$ on an open $a$ by $b$ rectangle had minimum per site $y<-A-\mu\rho$. Its matrix is real symmetric and block diagonal in both spin counts. Choose a real normalized lowest vector in one minimizing block. Its minimum is unchanged by allowing complex vectors.

Tile periodic squares of side $j\,\mathrm{lcm}(4,a,b)$ for arbitrarily large $j$, ordering the fermionic modes by tile. The product of tile vectors has energy per site exactly $y$. Each seam hop changes two tile counts and therefore has zero expectation, including wrap-around hops. The mode ordering may change a sign but cannot change this orthogonality. Every even operator within one tile retains its ordinary expectation. Taking sides strictly larger than both tile dimensions avoids identifications within a tile.

For each such torus now choose a **true minimum over all particle numbers** of the grand Hamiltonian. It has a real eigenvector, satisfies the global Rayleigh inequality, and its energy is at most $y$ times the volume. These are precisely the hypotheses in Solution.lean lines 1138–1140. The compactness conclusion, the symmetry averaging in lines 1486–1512 and the conversion in lines 1531–1551 preserve the upper energy bound $y$ and give the symmetric functional in Section 1. This contradicts that section. Taking a fixed-density minimizer in this compactness step would leave a gap for number-changing tests.

Consequently the finite **operator** inequality is
$$
 H_R-\mu(N_R-\rho |R|)\ \ge\ -A|R|I .
$$
It applies to an arbitrary marginal of a larger state since it holds on the full Fock space. In particular it applies to the 6 by 8 and 6 by 6 interiors and to every filtered array. There is no limiting error in the bound on any one of these open rectangles.

## 3. Seam energy, signs and counting

Write $G_0=H-\mu(N-56)$ on a single box. In the balanced proof one can also set $\mu=0$ when computing seam moments. Choose a real density matrix supported at the chosen eigenvalue $E$ and commuting with both spin counts. Symmetry averaging leaves these properties intact. In the product state, operators transferring different spin-count vectors between boxes are orthogonal, including when two seams meet at one box. This follows by conjugating with the independent phase rotations of the spin species in each box. The insertion of a sum of box Hamiltonians preserves these selection rules. For mixed states the argument applies to the trace, without asserting that the ranges of two transfers from different initial sectors are orthogonal.

For the real matrix $P$ of one spin on the common boundary define
$$
 C_{ij}=\omega(c_i^\dagger[c_j,G_0]),\qquad
 L_{ij}=\omega(\{[c_i,G_0],c_j^\dagger\}).
$$
Support at $E$ on **both** sides implies
$$
 C_{ij}=-\omega(c_i^\dagger(G_0-E)c_j),\qquad
 \omega(c_i(G_0-E)c_j^\dagger)=L_{ij}-C_{ji}.
$$
In particular $C=C^T$. No sign assumption on the addition or removal form is needed here. In a fixed canonical sector the adjacent energies could be smaller. The directed spin transfer has norm squared $\operatorname{Tr}(P(I-P))$ and moment
$$
 \operatorname{Tr}(P(L-C^T))-\operatorname{Tr}((I-P)C)
 =\operatorname{Tr}(PL)-\operatorname{Tr}(C)=u+v.
$$
The first term uses a particle in the source and addition in the destination. The second uses removal in the source and a vacancy in the destination. Reordering the operators in the transfer and its adjoint requires two odd crossings to group the two boxes, yielding a plus sign. The chemical terms $-\mu\operatorname{Tr}P$ cancel, as do the two tangential hopping traces. Both spins and both directions give $4S$ and $4(u+v)$ per seam. With unequal weights the surviving tangential contribution is the bond difference squared in [equation (W2)](WEIGHTED.md).

Flipping all fermion signs on one sublattice of the array negates the total seam hopping $W$ and preserves the product state. Thus the **expectations** of $W$ and $W^3$ vanish. No cubic operator identity is used. In the polynomial matching construction the same symmetry plus the individual box parities remove the additional cross terms, as detailed in [Section 3 of JOINT.md](JOINT.md).

## 4. Quantitative checks and scope

* The earlier proof takes $t_0=1265/10^6$, so $-A+t_0=-0.811800$. On the eight-site path the numbers above $1.001,1.533,1.880$ are $2,1,0$ by exact inertia. The joint Cauchy constant is $51976/25$. The finite-array quadratic has leading coefficient $538568/3125$, constant $1508353/31250$ and strictly negative discriminant. [verify.py](verify.py) checks these and a direct occupation-basis example.
* [check_seam.py](check_seam.py) checks the weighted norm, overlap and moment on small eigenstates. [check_matchings.py](check_matchings.py) enumerates all 823 and 10,012 matchings on the 3 by 4 and 4 by 4 grids, respectively, before restricting the family. These small cases are diagnostics for signs and counting. The proofs for arbitrary arrays are analytic.
* [verify_all.py](verify_all.py) reruns the finite certificates and diagnostics, including the [limit of the relaxation](LIMIT.md). These checks do not constitute a formal verification of the H11 argument or an experimental energy reproduction.

### Independent cross-checks

The complete finite output is in [check_output.txt](check_output.txt). Three further programs use different constructions.

1. [audit_gram.py](audit_gram.py) reconstructs each cut from the interior area and number of equivalent sides. For the two sets of weights, it checks the 32 leading principal minors of the four matrices by integer subset expansion. Ratios of principal cofactors to determinants give the inverse diagonals with and without the corner term. This avoids the inversions and the rank-one update in the primary calculation. At the stronger threshold the floors of $10^9 L_*$ and of $10^9$ times the per-site surplus are 43175315 and 4844.
2. [audit_seam.py](audit_seam.py) tests two different number-mixed ensembles on three open 2 by 2 boxes, with 24 modes. Each component is checked to be a grand eigenvector at the common eigenvalue. Two seams meet at a corner, and one crosses the middle box in the occupation ordering. In each ensemble $(f,g,d)=(131/144,25/36,17/9)$, while the three distinct-seam overlaps vanish.
3. [audit_filter.py](audit_filter.py) applies the entire filter and Hamiltonian to every component of product mixtures on 2 by 4, 3 by 3 and 2 by 5 grids. Each vertex in this diagnostic has two fermion modes. The calculation adds the signed amplitudes before evaluating the norm and both energy contributions. It checks 1,792 components, with eight fourth-order matchings on the largest grid. This tests the matching algebra independently of the 8 by 8 edge estimates.
