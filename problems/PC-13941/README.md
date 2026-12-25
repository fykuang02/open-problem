# A critical boundary with an entropy-driven ordered Gibbs layer

I disprove the lattice postulate in [PC-13941](https://openrsi.foundation/openrsi-physics/commons/p/PC-013941/) for the two-way local-channel relation allowed in the question. The counterexample is in two spatial dimensions. It has a critical low-energy theory with trivial condensable algebra, but the Gibbs state at a positive temperature requires depth proportional to the side length to prepare from the maximally decohered representative. This remains true even for unconstrained channels and fixed small error. The construction uses extra gapped degrees of freedom **on the physical boundary**, outside the critical scaling theory.

## Relation and example

Take equivalence to mean a channel circuit in each direction, of bounded depth and bounded gate diameter uniformly in system size. Gates are local CPTP maps with product fresh ancillas, no shared randomness or nonlocal feedforward, and respect the required strong symmetry. Identity circuits and composition give reflexivity and transitivity. I will exclude even the direction from the maximally decohered state with errors tending to zero in trace norm.

Take $\mathcal C=\mathcal C'$ the trivial symmetry and $A=\mathbf1$, $P=I$. This is a finite symmetry with no possible nontrivial condensable algebra. Trivial symmetry is sufficient because the proposed statement allows it. The argument also applies unchanged to **any** admitted critical model with a nontrivial faithful symmetry in spatial dimension two and trivial interface, by taking the added registers to transform trivially. More generally the proof only needs a product maximally decohered state on the original boundary.

Let the square torus have side $L\ge 6$. To specify a critical Hamiltonian $H_c$ explicitly, use qubits $\sigma_i=\pm1$ and the critical Ising probability measure
$$
 \pi_c(\sigma)\propto\exp(K_c\sum_{\langle i,j\rangle}\sigma_i\sigma_j),\qquad
 K_c=\tfrac12\log(1+\sqrt2).
$$
At each site project its qubit onto the normalized vector of square roots of its two conditional probabilities given its four neighbors, controlled in the neighbors' diagonal basis. Sum the complements of these projectors to obtain $H_c$. Its ground state is $\sum_\sigma\sqrt{\pi_c(\sigma)}|\sigma\rangle$, unique because the local amplitude ratios determine it along the connected spin-flip graph. Diagonal spin correlations are critical by the [full-plane critical Ising spin asymptotics](https://arxiv.org/abs/2104.12858), decaying as distance to the power $-1/4$. One can also see gaplessness directly. The state obtained by applying $\sum_i\sigma_i$ to this vector is orthogonal to it and has energy numerator at most $L^2$, since only the spin at the center fails to commute with each projector. Its squared norm divided by $L^2$ diverges by the divergent critical susceptibility. For this last bound one can first retain a fixed finite set of separations, use ferromagnetic correlation monotonicity to bound torus correlations below by those in a free box and then let the box grow to the critical plane. Finally increase the set of separations. Thus the boundary has a genuine gapless critical sector. The Ising flip need not be imposed as a symmetry in the choice of $\mathcal C$.

Add a separate quantum register at each site with one basis state labeled $s=0$ and $q=2^{200}$ states at **each** $s=\pm1$. The diagonal observable $s$ has norm one. Define the entirely local boundary Hamiltonian
$$
 H'=H_c\otimes I+I\otimes H_s,\qquad
 H_s=60\sum_i s_i^2-24\sum_{\langle i,j\rangle}s_i s_j.
$$
The large dimension is a fixed finite constant. Each active vertex has at most four neighbors, so $H_s\ge12\sum_i s_i^2$. Its unique ground state is the vacant product, and all excitations of the combined problem below 12 are precisely those of the original critical Hamiltonian. There is no change to its low-energy symmetry action or condensable algebra. This is the usual operation of adjoining a symmetric product phase at zero temperature. The extra sites are heated along with the physical boundary, and there are no interface defects.

[Wen et al., Sec. 3](https://arxiv.org/pdf/2612.02573) motivate the postulate by low-energy scale invariance. A gapped register with many excited states can order upon heating, a mechanism studied for example in [Schupper and Shnerb](https://arxiv.org/abs/cond-mat/0502033). I give a finite-size bound here to ensure that such ordering obstructs the proposed channel relation. It is consistent with [uniform high-temperature triviality](https://arxiv.org/abs/2611.26626), which only concerns temperatures above a threshold.

## A uniform lower bound on the correlation at temperature one

Use units with $k_B=1$. Since the two layers factor, it suffices to analyze $e^{-H_s}$. Conditional on the neighboring values the vacancy probability is
$$
 \left[1+2q e^{-60}\cosh(24\sum_{j\sim i}s_j)\right]^{-1}\le \delta_v=e^{60}/(2q).
$$
Consequently the active sites dominate independent Bernoulli sites of occupation probability $1-\delta_v$. Expose occupations one by one with independent uniforms, using the conditional bound also after averaging over all unexposed variables.

Given the active set, the signs are a zero-field ferromagnetic Ising model on its induced graph. For each edge expand the Boltzmann weight as
$$
 e^{24s_i s_j}=e^{-24}\big[1+(e^{48}-1){\bf1}_{s_i=s_j}\big].
$$
Calling the second choice an open edge, the sign sum gives a factor two per connected component. Conditional on the other edges, an active edge therefore opens with probability at least $(e^{48}-1)/(e^{48}+1)$. With a second independent family of uniforms the graph dominates the independent site and bond construction with site failure $\delta_v$ and bond failure $\delta_e=2e^{-48}$, discarding bonds at vacant sites. Conditional component signs are independent and fair. Thus $\langle s_a s_b\rangle$ for distinct vertices is the probability they belong to the same active open component, and $\langle s_a\rangle=0$.

Here are explicit bounds for the independent construction. A primal edge fails if either endpoint is vacant or its bond fails. Its failure probability is at most $\delta=2\delta_v+\delta_e<500^{-7}$. Any set of $\ell$ distinct edges contains at least $\ell/7$ with disjoint endpoints by greedy selection. Hence its joint failure probability is at most $500^{-\ell}$, since the selected failures are independent.

If two vertices do not connect, the edge boundary of the component reached from the first consists of failed edges. Count a vacant starting vertex as isolated. The dual boundary has even degree and decomposes into edge-disjoint simple cycles by splitting closed trails at repeated vertices. A primal path to the second vertex crosses the total boundary an odd number of times. There must be a noncontractible cycle, or a contractible one enclosing exactly one endpoint. A noncontractible cycle has length at least $L$ and there are at most $4 L^2 3^{\ell-1}$ possible walks of length $\ell$ of this kind. For a contractible simple cycle the lift bounding a disk around an endpoint has a starting vertex in a box of side at most $2\ell+3$ about that endpoint, so the corresponding count is at most $8(2\ell+3)^2 3^{\ell-1}$. Using $L\le\ell$ only in the noncontractible term gives
$$
 \Pr(a\not\leftrightarrow b)\le
 \sum_{\ell\ge4}4\big[2(2\ell+3)^2+\ell^2\big](3/500)^\ell<0.01.
$$
The ratio after the first term is below $1/50$. In particular $\langle s_a s_b\rangle>0.99$ even at separation $\lfloor L/2\rfloor$. All bounds have strict slack, so an open temperature interval works.

## Consequence

The normalized identity $P/\operatorname{Tr}P$ is a product. Under a depth-$d$ circuit of gate diameter at most $r$, two observables at distance greater than $2dr$ have independent outcomes, by disjoint backward cones and the product input. If the output two-site marginal were within trace norm $\epsilon$ of the Gibbs marginal, both single-site means would have magnitude at most $\epsilon$, and the product expectation would have to exceed $0.99-\epsilon$. This is impossible even at $\epsilon=1/4$. In particular, a circuit achieving that tolerance needs $2dr\ge\lfloor L/2\rfloor$.

This disproves the every-positive-temperature claim for the stated lattice class and chosen relation. It gives no obstruction specific to heating only continuum critical modes in a model stripped of extra gapped registers. It also does not address a sufficiently small temperature interval depending on a fixed microscopic Hamiltonian, or an alternative definition of mixed-state phases.

Run **python -I -B -X utf8 check.py** using the standard library. It checks the numerical margins by rational bounds and the sign-to-connectivity identity by exact enumeration with vacancies.
