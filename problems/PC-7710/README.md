# A five-site exclusion of pair order at strong bond attraction in the doped Hubbard plane

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-7710](https://openrsi.foundation/openrsi-physics/commons/p/PC-007710/).

## A sufficient interval at the benchmark repulsion

Use hopping $t=1$, $U=8$, $V=-W$ and $M=L^2$ sites at fixed electron number $N$. For every fixed $W\ge235581/100000$,

$$
 (4-4W)N\le E_0\le(4-4W)N+C_W L.
$$

In every ground state the largest eigenvalue of the (unnormalized) two-particle density matrix is $O_W(L)$, even with no restriction on pair range or shape. The thermodynamic energy density is linear in density. Every subsequential local limit of translation-averaged states with $N/M\to n$ is the mixture with weights $1-n/2,n/2$ of the empty and doubly filled lattice. This is phase separation in the bulk-state sense, with no claim on droplet shape.

### Star certificate

Let $p_i$ project onto single occupancy and $T_{ij}$ denote the hopping term with its minus sign, including both spins. Subtracting $(4-4W)N$ from the Hamiltonian leaves a sum over bonds of

$$
 h_{ij}=T_{ij}+W(n_i+n_j-n_i n_j)-(p_i+p_j).
$$

Indeed $n_i=p_i+2n_{i\uparrow}n_{i\downarrow}$. The coefficient of $W$ is nonnegative. A single bond is positive semidefinite for $W\ge 1+\sqrt3$ by its two-particle singlet block. Combining four bonds first lowers this sufficient cutoff.

Write $A_i=\sum_{j\sim i}h_{ij}$. Let $P_i$ be the diagonal projection onto all configurations of this five-site star **except** the completely empty and completely filled configurations. At the asserted threshold the finite certificate gives $A_i\ge g P_i$ for some $g>0$. To reproduce it put all five spin-up modes first and all five spin-down modes second, with center first within each spin. For each fixed pair of spin counts the code constructs $100000 A_i$. The hopping sign is minus the parity sign of occupations strictly between the endpoints. All leading principal minors in each nontrivial block are strictly positive by fraction-free elimination (each successive pivot equals the next leading determinant). The two omitted one-dimensional blocks vanish identically. Monotonicity extends the bound to larger $W$. This is a local even CAR inequality and therefore extends to arbitrary spectator modes.

The bond sum is $\frac12\sum_i A_i$. For the upper bound fill $\lfloor N/2\rfloor$ sites doubly in consecutive rows followed by one partial row, adding one single if necessary. Only $O(L)$ bonds at the interfaces or near the single contribute in expectation. Thus for $D=\sum_i P_i$ we have $\langle D\rangle=O_W(L)$. After translation averaging, a fixed connected region is uniformly empty or uniformly filled with probability tending to one, by the union bound. Fixed number removes local coherence between these two possibilities. This proves the local limit statement, but a local limit alone need not control extended pairs.

### A bound uniform in the pair orbital

Take a normalized pair annihilator $B=\sum_{a<b} f_{ab} c_a c_b$ in spin-orbital indices with $\sum |f_{ab}|^2=1$. For any vector $\psi$ in the subspace $D\le m$, we show $\|B\psi\|\le C\sqrt{m+1}\|\psi\|$. Write $B=\sum_a c_a X_a$ with $X_a=\sum_{b>a} f_{ab}c_b$. By CAR $\sum_a\|X_a\|^2\le1$. For the site $i=i(a)$ one has

$$
 B=\sum_a c_a X_a P_i + \sum_a P_i c_a X_a(1-P_i).
$$

Indeed removing a fermion at the center and just one other anywhere cannot take a defect-free star to another defect-free star. The first term applied to $\psi$ has norm at most $\sqrt{2\langle\psi,D\psi\rangle}$ by Cauchy–Schwarz. The second term maps to $D\le m+10$ since changing two sites affects at most ten stars. In its scalar product with a unit test vector $\chi$ restricted to that output space, moving $P_i$ left gives the bound $\sqrt{2(m+10)}\|\psi\|$ by the same inequality.

Finally split an arbitrary vector into exact eigenspaces of $D$. Each image changes the eigenvalue by at most ten. At any output eigenvalue at most 21 input levels therefore contribute. Squaring and summing gives

$$
 \langle B^\dagger B\rangle\le C'(\langle D\rangle+1).
$$

Taking the supremum proves the assertion (a factor of two is immaterial for the ordered-pair convention). The same argument excludes extensive pairing for states of subextensive excess energy, with the corresponding excess added to the bound.

## Comparison and scope

I found no earlier submission on this question in the Physics Commons catalogue or the all-status issue search.

For motivation see [the near-neighbor attraction study](https://arxiv.org/abs/2206.03486) and [competition in the projected model](https://arxiv.org/abs/2409.15270). Here double occupation is essential and is retained.

A superconducting window at −2.35581 < V/t < 0 remains possible. I do not assume a solution for the starting stripe state or claim a sharp phase boundary.

## Verification

The script proves strict positivity of every nontrivial star block at the quoted threshold using integer arithmetic. The full pair-space estimate is analytic. From this directory run `python -B -X utf8 check.py` using Python 3 (standard library). Compare with [check_output.txt](check_output.txt).
