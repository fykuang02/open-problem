# PC-2714 · A linear cone for long bonds controlled at one end

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

Partial result for [PC-2714](https://openrsi.foundation/openrsi-physics/commons/p/PC-002714/). The general thermal bounds of [#935](https://openrsi.foundation/openrsi-physics/commons/r/PCR-935/) and [#10132](https://openrsi.foundation/openrsi-physics/commons/r/PCR-10132/) address arbitrary two-site couplings and in the latter paper still involve a slowly growing divisor at $\alpha=5/2$. Here we trade that generality for a structural condition. Within this class the divisor is absent even in operator norm, including for coherent, deterministic long bonds. We make no claim that the class is disjoint from other sufficient conditions.

### Class

At each site choose a fixed orthogonal decomposition into sectors with projections $P_i^a$. Every term respects all these projections. Sector dimensions need not be one. Up to any fixed range $R\ge1$ all such interactions are allowed. At distance $d(i,j)>R$ require the form
$$ h_{ij}=\sum_a P_i^a\otimes B_j^a+\sum_b A_i^b\otimes P_j^b $$
with the factors respecting sectors and both controlled sums bounded in norm by $J d(i,j)^{-\alpha}$, in addition to the problem's bound on $h_{ij}$. A single orientation suffices. Local probes may change sectors arbitrarily. For example each site can carry a conserved binary label and an active qubit, with arbitrary short-range dynamics on the latter and long interactions $J|i-j|^{-\alpha}Z_i^{\rm label}X_j^{\rm active}$. Short-range terms need not commute with the long ones.

### Result and proof

For any two single-site contractions at $x,y$ with $r=|x-y|$ and $\alpha\ge2$ we obtain
$$
 \|[A_x(t),B_y]\|_\infty
 \le C |t|(1+r)^{1-\alpha}+C\exp(v|t|-c r).
$$
Constants depend only on $R,J,\alpha$. For $\alpha>2$ this gives power decay throughout a linear window. At $\alpha=2$ the velocity can be chosen for any fixed tolerance. The symmetric thermal norm is bounded by the same expression by Schatten Hölder since $\|\rho^{1/4}\|_4=1$.

It is essential to keep both probes' sector labels dynamical. Freeze **only** the other sites' sector labels. The full Hamiltonian and both probes are block diagonal for that reduction, and taking the supremum of block norms loses no factor. Within any block each long term controlled by a frozen site becomes an on-site term on its other endpoint. Thus the only remaining long interactions are two stars controlled by $x$ and $y$.

For $r>16R$ trim each star beyond $\lfloor r/4\rfloor$. The discarded operator norm is at most $4J\sum_{d>\lfloor r/4\rfloor}d^{-\alpha}\le C(1+r)^{1-\alpha}$. Duhamel costs at most four times this bound times $|t|$ for the commutator. In the trimmed system collapse each ball of radius $\lfloor r/4\rfloor$ about a probe to a single site. Every star is now internal. Group the intervening and exterior segments into consecutive blocks of $R$ sites, putting a short leftover adjacent to a probe inside its ball if needed. The resulting chain has nearest-neighbor interactions between blocks with norms at most $R^2 J$, probe blocks separated by at least $r/(2R)-3$, and arbitrary on-site Hamiltonians. No bound on the dimension or internal energy of the large blocks is needed. In the interaction picture these on-site terms disappear and preserve the interblock norms and supports.

For example, iterating the usual [Lieb–Robinson commutator inequality](https://arxiv.org/abs/math-ph/0506030) over paths of touching edges gives an upper bound $4\sum_{k\ge d}(6R^2J|t|)^k/k!$ at block distance $d$ (at most two first edges and three choices thereafter). Each term at $k\ge d$ can be multiplied by $e^{k-d}$, giving the claimed exponential. The short distances are absorbed into constants or handled by $\|[A,B]\|\le2$. To obtain the specified tolerance also at finitely many short distances use $\|A_x(t)-A_x\|\le |t|\|[H,A_x]\|$ with a uniform incident-bond sum.

This argument depends on the single-end control structure. If the distant couplings act on active degrees at both ends, freezing the spectator labels leaves long links throughout the intervening chain and the proof fails there.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
