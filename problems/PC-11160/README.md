# PC-11160 · Thermal dephasing of a statically stable logical space by parallel winding errors

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011160/) · [Original and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10237)

**Correction and new partial result.** As Schuture observed in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10237#issuecomment-8121376629), the old hypothesis of a complete bounded-weight logical basis already admits a decomposition into bounded-diameter logical generators. Split each word into components under common checks. Different components have no check in common and must therefore separately commute with all checks. I no longer use that hypothesis as evidence about stable memories.

Here a maximal *commuting* set of logical operators suffices, their weights can diverge and every nontrivial logical can have diverging diameter. For each fixed positive bath temperature I give an analytic-pressure example with perturbatively stable ground band and with optimal recovered qubit entanglement fidelity at most $1/2+o(1)$ after two fixed clock intervals. The aspect ratio is chosen for the specified bath. This is a restriction on possible examples. No general implication from analyticity is claimed.

## 1. Parallel dephasing criterion

Consider a commuting Pauli check Hamiltonian with one prescribed ground syndrome and $k$ encoded spins. Use independent single-qubit Pauli reservoirs resolved by energy difference, with all jump rates in $[u,U]$ at the fixed temperature, $u>0$. The Hamiltonian and any additional coherent shift are scalar within each syndrome. This covers a standard independent-bath Davies choice without an extra shift. On a definite syndrome each jump acts by one Pauli with a syndrome-dependent rate. Its frequency depends only on checks through that qubit. Thus on ground input, including a reference, the channel is a mixture over classical Pauli histories. Propose each site and Pauli type at rate $U$ and accept marks below its rate divided by $U$.

Let $Z_1,\ldots,Z_k$ denote independent commuting logical Paulis. In each of $g$ intervals of duration one choose some physical representatives. Require within that interval that their neighborhoods (support plus all qubits sharing a check with it) be disjoint. Include arbitrarily many copies of a given $Z_j$. For a representative of weight $w$ and neighborhood size $b$ put
$$
 a=e^{-3Ub}\min(1,u)^w.
$$
In its neighborhood use two disjoint events. Require either no proposals, or precisely the one proposal of the required type on each support site with a mark below $u/U$, and no other proposals. The probabilities are $e^{-3Ub}$ and $e^{-3Ub}u^w$. Thin independently to probability $a/2$ apiece. Conditional on success there is a fair bit choosing between identity and the representative. No outside proposal can read an intermediate change of syndrome, and at the end the syndrome is the same in both branches. The fair bit is hidden even conditioned on all remaining proposal data and success indicators, excluding the successful neighborhood histories themselves. Disjoint trials are independent and subsequent acceptance decisions cannot depend on the bit. Pauli phases disappear in conjugation.

Let $A_j$ be the sum of $a$ over trials of $Z_j$. The probability that any direction lacks a successful trial is at most $\sum_j e^{-A_j}$. Otherwise commute the independent fair bits to the input. Their twirl is complete dephasing in the joint logical eigenbasis, since the joint eigenspaces are one-dimensional. This is entanglement breaking, even under an arbitrary outer encoding and recovery. A separable two-qubit state has Bell overlap at most $1/2$, hence
$$
 F_e^{\rm opt}(g)\ \le\ \frac12+\frac12\min\{1,\sum_j e^{-A_j}\}. \tag{1}
$$

## 2. Analytic bulk with stable ground band

Use the square toric code on an $L\times w$ torus with qubits on edges, $w=\lceil a_0\log L\rceil$. Both circumferences diverge and a fixed-radius ball is eventually a square-lattice ball. Use unit penalties $(1-S)/2$ for every star and plaquette. There are $n=2Lw$ spins and two global parity constraints on the checks. Summing the even excitation numbers of each type gives
$$
 Z=\left((1+e^{-\beta})^{Lw}+(1-e^{-\beta})^{Lw}\right)^2,\qquad
 \lim n^{-1}\log Z=\log(1+e^{-\beta}).
$$
The fourfold ground degeneracy is included. Primal $Z$ and dual $X$ cycles generate the logical algebra modulo contractible boundaries. Winding requires at least $w$ steps and diameter at least $\lfloor w/2\rfloor$ up to the edge convention.

To verify static stability use [Yin and Lucas, Theorem 2, formal version, Appendix C, (C1)–(C5)](https://arxiv.org/pdf/2411.01002#page=20). Here are details for the changing aspect ratio. The check graph has uniformly bounded degree and balls of radius $r$ have at most $C(1+r)^2$ sites, by projection of the infinite lattice. A stabilizer on $M<w/2$ edges has $X$ and $Z$ parts each partitionable into contractible cycles of total length at most $M$ per type. Lifting and filling each cycle inside its square bounding box costs at most a constant times the square of its length. Project back and add modulo two. This gives quadratic check soundness up to $\lfloor w/3\rfloor$, uniformly in $L$. The finite-dimensional polynomial case of their Appendix B, condition (B25), applies. The check gap is at least one.

Thus $d_s=\min(d,d_c)\ge c_d\log n$ eventually, for instance $c_d=a_0/6$. Choose their $\kappa_1>2/c_d$. Sufficiently weak bounded-range static perturbations with bounded local strength meet (C3), since the support-size weight is a fixed constant on these terms and decomposition into Pauli and syndrome components costs a bounded factor. Their theorem keeps the four-state band gapped, with splitting at most $C n\epsilon e^{-\kappa_1 d_s/2}=o(1)$, for perturbation norm $\epsilon$ in that convention. The allowed strength may depend on $a_0$. This verifies the ground-space part of the stability condition. It makes no dynamical assertion about a perturbed bath.

## 3. A finite-temperature exclusion in that class

Take the two commuting logicals to be the primal and dual loops both winding the short direction. They use different edge orientations and pair with the two complementary long loops. Each has at least $\lfloor L/5\rfloor$ parallel representatives with disjoint neighborhoods within its own time interval. Each word has weight $w$ and neighborhood size at most $13w$, since an edge belongs to four checks of weight four. With
$$
 B=39U+\max(0,-\log u),\qquad 0<a_0<1/B,
$$
each budget is at least $\lfloor L/5\rfloor e^{-Bw}$, of order at least $L^{1-a_0B}$. Equation (1) gives $F_e^{\rm opt}(2)\le 1/2+\exp[-c L^{1-a_0B}]$. No choice of readout or use of the two logical qubits can overcome this loss. The argument uses no bounded logical generator and does not need simultaneous erasure of a conjugate pair.

For each fixed bath one can choose such a positive aspect coefficient first and then a nonzero static perturbation threshold. Conversely, for given geometry the bound only applies at temperatures satisfying the displayed rate condition. It does not exclude longer lifetimes at lower temperatures on that same sequence. It also does not address bounded aspect ratio square tori through the winding estimate. The point for the question is an explicit obstruction even after imposing static protection and analytic pressure. A universal necessity of a transition remains unresolved.

[Finite checks](winding.py) · [Output](winding_output.txt). The script verifies the torus ranks, commutation, trial separation and the logical dephasing map. The original checks concern the earlier bounded-basis argument only.
