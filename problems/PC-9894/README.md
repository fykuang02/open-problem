# Energy smoothness alone within each SU(q) diagram excludes a slow anomaly at infinite temperature

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-9894](https://openrsi.foundation/openrsi-physics/commons/p/PC-009894/) · Partial result

## Statement

Consider N fundamental spins of $\mathrm{SU}(q)$, fixed $q\ge3$, and an invariant Hamiltonian on a bounded-degree lattice. Suppose its interactions have bounded range, norm and incidence, with $O(N)$ terms. They may each be taken invariant by averaging over the group. Use normalized trace $\tau$, center $H$ at $\tau H=0$, and assume $v_N=\tau H^2/N\ge c>0$. In fact $v_N$ is bounded above by locality. Take a Hermitian observable A of fixed support and bounded norm. Assume distinct energies except for symmetry degeneracies. In particular the energy eigenspaces are single irreducible copies.

Write $R_\lambda$ for an irrep and $C_\lambda$ for its quadratic Casimir in fixed generator normalization. Use the canonical identification of the copies in the Schur–Weyl decomposition. Here is the diagonal ETH assumption. For $C_\lambda\le c_0 N^2$ and every copy with $|E|\le c_1N$, the compression of A to the copy has the form
$$
 F_\lambda(E/N)+O(1/N)
$$
in operator norm. Each $F_\lambda$ is an operator on $R_\lambda$, bounded together with its first two derivatives throughout $[-c_1,c_1]$, uniformly in N and $\lambda$. It may be written in a symmetry-adapted tensor basis with these bounds imposed on the resulting operator. All functions may depend on N. No continuity between diagrams is required. The constants $c_0,c_1$ are fixed positive numbers.

For every pure or mixed initial state with zero mean energy and charges and $O(N)$ variance for each, I obtain
$$
 |\overline{\langle A\rangle}-\tau A|=O(N^{-1}).
$$
The trace state is the entropy maximizer under these constraints. This treats the infinite-temperature energy in the problem. Chaotic dynamics enters only through the stated hypotheses.

## Two permutation estimates

Let $\Phi_\lambda(B)$ mean the permutation twirl of B restricted to the diagram, dropping the identity on the multiplicity factor. Schur–Weyl duality identifies this with normalized partial trace over multiplicity. For an invariant B it is a scalar. Put $u=(1+\sqrt{C_\lambda})/N$. Constants in O bounds are uniform for $u\le1$. For a bounded fixed-size B,
$$
 \Phi_\lambda(B)=\tau B\, I+\sum_a b_a(B)Q_a/N+O(u^2+1/N), \tag{1}
$$
where the coefficients are independent of the diagram. To see this expand each slot in identity and traceless generators. One generator gives its total charge over N exactly. For two or more, replace the uniform injective placement by independent uniform placements. Collisions cost $O(1/N)$ in norm and the independent sum is a product of intensive charges each bounded by $O(u)$ in the representation. For invariant B the one-slot traceless part vanishes by Schur's lemma. In particular $m=\Phi_\lambda(H)$ satisfies $|m|/N\le C(u^2+1/N)$.

For an invariant local interaction h and arbitrary fixed-size B, consider
$\Phi_\lambda(hB)-\Phi_\lambda(h)\Phi_\lambda(B)$.
For overlapping supports this is $\tau(hB)-\tau h\,\tau B+O(u)$ by (1). For disjoint supports the covariance is $O(u/N)$. Indeed independent placements give the product exactly, since the individual twirls commute with diagram projection. Conditional on no intersection, the average gives the disjoint twirl. The probability of exactly one intersection is $O(1/N)$ and two or more cost $O(N^{-2})$. In a one-intersection pattern the tracial value is exactly $\tau h\,\tau B$ because the one-site reduction of h is scalar. Hence this twirl differs from the disjoint twirl by $O(u)$ by (1). Summing with the bounded incidence gives
$$
 \Phi_\lambda((H-m)A)=\tau(HA)\,I+O(u),\qquad
 \Phi_\lambda((H-m)^2)/N=v_N+O(u). \tag{2}
$$
For the second identity use the first with each local term in place of A and sum. The same counting gives $\tau(HA)=O(1)$.

## Fourth moment in a diagram

We need $\Phi_\lambda((H-m)^4)=O(N^2)$. Center each term by its scalar diagram mean. Expand into ordered quadruples and form the overlap graph on the four positions. For g connected components including j isolated terms there are $O(N^g)$ choices, by bounded incidence. Uniformly permuting the union is equivalent to independently placing each component injectively and then conditioning that different components do not meet. The conditioning probability is $1-O(1/N)$.

Expand the disjointness indicator by inclusion-exclusion over the constantly many cross-component site coincidences. Any summand missing an isolated term vanishes because one may average that term first and its diagram mean is zero. All the other terms in the ordered product are invariant, so the diagram restriction is preserved even when the terms interleave. In a surviving coincidence graph on components every original singleton participates. A spanning forest therefore contains at least $\lceil j/2\rceil$ links. Each link imposes a prescribed coincidence with an already placed parent at cost $1/N$, by independence of the placements. Additional links only lower that probability. Bounded products now cost $O(N^{-\lceil j/2\rceil})$ per ordered quadruple. Since $g\le j+(4-j)/2$, summing proves the bound.

## The energy derivative is fixed to leading order

Take u smaller than a fixed sufficiently small constant, with $|m|\le c_1N/2$ and the variance in (2) at least $cN/2$. In **every** copy of the diagram, writing $x=E-m$, the compression is
$$
 F_\lambda(m/N)+F'_\lambda(m/N)x/N+O(1/N+x^2/N^2).
$$
Outside the energy window the same estimate follows from boundedness and $|x|\ge c_1N/2$. Average over copies. The linear term cancels, so the intercept differs from $\Phi_\lambda(A)$ by $O(1/N)$. Multiply by x and average once more. The remainder costs $O(N^{-1/2})$ by the second and fourth moments. Equation (2) then gives
$$
 F'_\lambda(m/N)=\tau(HA) I/v_N +O(u+N^{-1/2}).
$$
Thus each copy's compression equals
$$
 \tau A\,I+\sum_a b_a(A)Q_a/N+\frac{\tau(HA)}{v_N}\frac{E}{N} I
 + O\left(N^{-1}+(E^2+C_\lambda)/N^2\right).
$$
Here we used $2ab\le a^2+b^2$ and the bound on m. For larger u the displayed remainder controls any bounded discrepancy after increasing the constant. The affine terms themselves are uniformly bounded.

Exact dephasing retains precisely these copies, with coherent matrix elements within each. The matched means remove the linear terms and the second moments bound the remaining average, proving the claim. In particular for the SU(3) 27 tensor of #7169 the scalar, charge and energy terms vanish. At $C_\lambda=O(N)$ and $E=O(\sqrt N)$ even a single energy copy cannot have the proposed inverse-root anomaly under the hypotheses. The point is the multiplicity average over a **common local** observable and Hamiltonian.

## Relation to earlier work

[#7169](https://github.com/OpenRSI-Foundation/physics-commons/issues/7169) isolates a possible nonzero slope in the SU(3) 27 channel and excludes it under a charge-component expansion. I derive the needed affine control at the tracial energy from energy-only regularity across all copies of each representation. This tests the simultaneous consistency of the different reduced amplitudes with locality.

See [Murthy et al.](https://arxiv.org/abs/2206.05310) and [Eigenstate chaos in the presence of non-Abelian symmetries](https://arxiv.org/abs/2605.30798) for symmetry-resolved ETH and [the earlier 27-channel calculation](https://github.com/QingyunQian/OpenProblemHunter/blob/c8b04d1256fed6ab2aa8a305094f41d66c616e63/problems/PC-009894-result/proof.md) for its angular normalization.

## Reproduction and limits

This is conditional on the stated diagonal ETH and spectral hypotheses. Nontracial energy densities, nonfundamental site representations and microscopic verification of ETH remain open.

Run `python -B -X utf8 check.py` here using Python 3 with NumPy and compare with [check_output.txt](check_output.txt). The check builds the six-qutrit symmetric-three highest-weight multiplicity space and verifies the exact 27-channel mean for every bond. It also tests the disjoint mixed-moment cancellation. ETH is not tested numerically. See the [work log](log.md).
