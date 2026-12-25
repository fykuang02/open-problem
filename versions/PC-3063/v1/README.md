# PC-3063 · Undecidable Bell-sector readout with a fixed rational bulk

## Result

There is no always-terminating algorithm for the stated distinguishability problem on finitely specified families, even under all the following restrictions:

* The open-chain bulk is a **single fixed finite list of translation-invariant rational local rules**, with fixed boundary rules and fixed local dimension. The Hamiltonian under test has fixed rational couplings independent of size.
* The input is a finite classical word in otherwise blank product data, with a choice of one of two adjacent Bell pairs. Each sector is specified uniformly as the invariant space generated from that preparation by the local terms, and is irreducible under them. Its dimension is quadratic in length. Both preparations have the same energy density and charges.
* In the yes case a fixed one-site test gives an asymptotic gap one. In the no case **all** constant-depth circuit preparations in the two sectors have indistinguishable infinite-time averages on every bounded number of sites, even allowing locations to vary.

This addresses the general algorithmic question. It is compatible with finite-instance commutant tests and with criteria on restricted physical families. The criterion inside the family constructed here is whether a deterministic reversible sweep ever fires its report rule on the unbounded tape. This is equivalent to the usual halting problem. The construction is deliberately computational. It gives no undecidability claim for typical couplings or for a particular pair-flip model.

[Qian, #2968](https://github.com/OpenRSI-Foundation/physics-commons/issues/2968), [Titov, #2991](https://github.com/OpenRSI-Foundation/physics-commons/issues/2991) and [#5187](https://github.com/OpenRSI-Foundation/physics-commons/issues/5187) analyze local probes in mobile Bell sectors. Section 7 of #2991 encodes undecidability in a size-dependent coupling or a computable real. Here **all** interaction matrices, coupling values and boundary rules can be fixed once and for all. [Shiraishi and Matsumoto](https://arxiv.org/abs/2012.13890) study undecidability of relaxation with a different decision predicate. The extra difficulty here is quantification over possible preparations inside the sector. For general context see [Quantum Fragmentation](https://arxiv.org/abs/2604.06461).

## 1. A swept history path

Use the standard undecidability of halting for a fixed deterministic universal Turing machine on a half-line with a finite input word. This is the only computational undecidability result used. We give the local simulation to specify the quantifiers. The tape has cells $1,\ldots,L$, with a fixed left delimiter and the input followed by blanks. There is a boundary site 0. One can pad all cells to common local dimension. Inputs are used for all sufficiently large sizes. Make entry to the machine's halting state $q_f$ an event that happens at most once. On its next step change to a dummy stationary state that stays there forever. Start in a nonhalting state. The machine respects the left delimiter.

Each cell has a tape symbol, a marker bit for the simulated tape position, a history symbol with a blank value, and a second marker bit for the next history slot. The two markers start at cell 1. Exactly one moving head occupies a tape cell, initially 1. It has a finite control with a direction and carries a qubit. One round trip of this head simulates one step. The head moves across the tape and back, processing a center $j$ just before moving. At $L$ on the outward sweep change direction at the same site. At 1 on the return change direction at the same site. Thus a complete round uses $2L$ elementary moves.

The following **partial injective** local updates specify the transitions. A pass always leaves the checked data unchanged. Each test and write needs only the center and its two neighbors, with boundary information at the ends.

* Outward, before processing the simulated marker the control is $R_0(q)$. If the marker is absent at $j$, pass. If present with symbol $a$, compute the machine instruction $(q',a',v)$ with $v\in\{-1,0,1\}$. Write $a'$, move this marker to $j+v$ and take control $R_1(\alpha)$ with $\alpha=(q,a)$. Require an available destination if $v\ne0$. No transition is made for an out-of-bounds move. In $R_1(\alpha)$ pass only if the simulated marker is absent at $j+v(\alpha)$, taking sites outside the tape as absent. A real update is recognizable in reverse by this marker at the indicated offset. The pass restriction always holds at later centers since the updated marker was placed at $i+v(\alpha)$ with $i<j$.
* At the right turn require the resulting $R_1(\alpha)$ and rename it $L_0(\alpha)$. On the return in $L_0(\alpha)$ pass if the history marker is absent at $j$. If present, write $\alpha$ into its blank slot, move this marker one cell right and take control $L_1(q')$, with $q'$ determined by $\alpha$. Require a free destination in the tape. When the marker is at $L$, that deposit is impossible and the path stops. In $L_1(q')$ pass only if the history marker is absent at $j+1$. Again the true deposit is distinguishable in reverse by that marker and the saved symbol. Subsequent passes are allowed because the head is now moving left.
* At the left turn require the resulting $L_1(q')$ and that the history marker is now absent at site 1. Rename the control $R_0(q')$. This condition excludes an incoming edge at the initial state. At this turn only, if $q'=q_f$, also perform the unitary in §2.

The update and move are one rule, moving the head flag and its qubit into an empty head slot at the destination. The wider of the tested and moved intervals has constant size. Use left and right end rules in place of bulk rules there. The controls distinguish the two phases within a direction. The destination position and direction specify the preceding position, including at the turns. The disjoint-image tests and retained $\alpha$ above then make the reverse move unique. If desired each finite pattern of inspected classical registers can be written as a separate partial matrix unit. Omitted data are spectators. This gives a uniform list of forward transitions $T_a$.

Put $h_a=T_a+T_a^\dagger$ and take coupling one for all these terms. A valid initial state generates a path with no branches: every snapshot has its stated successor and predecessor only, apart from the two endpoints. The simulated marker begins at 1 and moves by at most one per round, so no right boundary problem can arise before round $L$. There are $L-1$ full rounds followed by at most one partial round. On a nonhalting computation the last round may stop early at the right boundary, which only changes the path length by $O(L)$. Denote the number of vertices by $T=2L^2+O(L)$.

At every vertex record $(j,\nu,a)$ where $j$ is the moving position, $\nu$ the direction and $a$ the history marker position. This triple never repeats. In round $r$ the history marker is $r$ on the outward sweep and on the return down through $j=r$, and $r+1$ on the remainder of the return. For a given return marker $a$, the portions from rounds $a-1,a$ occupy disjoint ranges of $j$. Each individual position of either marker (moving head or history slot) occurs in at most $O(L)$ vertices.

## 2. The sectors and ordinary charges

Entangle an anchor qubit at site 0 with the moving qubit in
$\Phi_\pm=(|00\rangle\pm|11\rangle)/\sqrt2$. The reporter at site 0 starts at zero. At the designated left turn act on anchor and adjacent moving qubit and the reporter by
$$
 I+|\Phi_-\rangle\langle\Phi_-|\otimes(X-I).
$$
This real rational unitary writes the sign in the reporter while preserving each Bell vector. All other moves transport the qubit untouched. For each sign let the sector be the span of the individual snapshots with that sign and the prescribed reporter. Each is invariant under every $h_a$ separately and their orthogonal projectors commute with all terms. The ordinary number charges of the moving head and the two marker species are all one, independently of sign. The clock and tape alphabets do not label additional imposed ordinary charges.

For clarity one may include separately tunable diagonal local selectors for head position and direction, for the history marker position, and at the boundary for a head at 1 with a prescribed Bell sign against the anchor. These preserve both spaces. Use coupling zero for these selectors in the tested Hamiltonian. Products of the first selectors isolate individual vertices by the triple property. Adjacent hopping then generates all matrix units within each path, and the boundary sign selectors separate the two paths. Thus these are irreducible sectors for the local term family. Equivalently they are generated by that family from the two specified neighboring-pair preparations. No sector description requires a decision about eventual halting or any solution of a spectral problem. Their tested Hamiltonians are the ordinary path adjacency matrix, so all states in either sector have energy density tending to zero. One can also use equal positive weights on the two complementary sign selectors and on partitions of identity by the other selectors when their sum adds a scalar.

These sectors require entangled states. In either sector the anchor has zero $X$ expectation, yet its correlation with $X$ on the head qubit at site $j$, taken as zero on vacancy, equals the signed probability of the head there. At least one is nonzero. Factorization of separated observables in a constant-depth circuit from a product input forbids any amplitude on snapshots with head farther from the anchor than the circuit light-cone diameter. Since many such snapshots occur, no uniformly shallow basis can span either sector. The sign is read out jointly with the moving head and need not reside in any fixed small interval at a typical late time.

## 3. Uniformity over preparations

Use bounded depth and bounded gate range independent of $L$, without postselection. A preparation in one sector has nonzero amplitude at only $B=O(1)$ snapshots. Indeed two possible head positions farther apart than twice the preparation radius would have independent nonzero occupancy probabilities, contradicting the one-head constraint. The same argument applies to the unique history marker. Hence both position sets have bounded size and the triple determines a vertex. This also applies to products and to bounded-depth local channels with uncorrelated ancillary inputs.

Here is a useful path estimate. For an initial density matrix supported on at most $B$ of the $T$ vertices, let $\bar\rho$ be the infinite-time average, $p_j=\bar\rho_{jj}$. Then
$$
 p_j\le 2/(T+1),\qquad
 \sum_j|p_j-1/T|=O((1+B^2)/T).
$$
Indeed the nondegenerate sine eigenvectors have entries $\sqrt{2/(T+1)}\sin(\pi k j/(T+1))$. With spectral probabilities $w_k$ the diagonal is
$$
 p_j=\frac{1}{T+1}\sum_{k=1}^T w_k[1-\cos(2\pi k j/(T+1))].
$$
The $w_k$ extend evenly and periodically to period $2(T+1)$, vanishing at $0,T+1$. They are linear combinations of cosines of frequencies $a\pm b$ with $a,b$ in the initial support, by the sine product formula. Orthogonality on the full period shows that $p_j=1/(T+1)$ except where $2j\equiv\pm a\pm b\bmod 2(T+1)$. There are $O(B^2)$ exceptional sites. This proves both bounds.

If the machine never halts, the reporter stays zero. For a norm-one observable on at most $k$ sites, exclude all snapshots with moving head or history marker on any of those sites. They have total dephased probability $O(k/L)$ by the first path bound. Projecting them out changes the expectation by $O(\sqrt{k/L})$ by Cauchy–Schwarz on the diagonal blocks and cross blocks. On the remaining subspace a local matrix element between different snapshots vanishes. Their triples differ and that difference is detectable outside the tested support. Diagonal local marginals agree for the two signs since the moving half of the Bell pair is outside. The second path bound now gives a vanishing difference for every pair of allowed preparations, including different preparation depths and different coherent superpositions. Mixtures of such preparations obey the same conclusion for a common depth bound.

If the machine halts after $h$ steps, every sufficiently large chain executes the report at the end of round $h$. Use the initial snapshots as the two preparations. Only $O(hL)$ vertices precede the report. Their total averaged probability tends to zero by the first bound. The local reporter projector therefore has gap tending to one. Both cases concern exact infinite-time averages at each finite size before the size limit.

An always-terminating decision procedure for the question's general data would now decide whether the fixed universal machine halts on its finite input. This rules out such a procedure, including any eigenbasis-free one. The result leaves useful tests based on extra structure, finite certificates or nonterminating limits intact. Local visibility here has no implication of thermalization within a sector.

## Checks

Run `python -I -B check.py` with NumPy. It checks the position coding of complete sweeps ending at the final blocked deposit, the disjoint-pass conditions, the sine dephasing bound and the rational Bell report unitary. These tests illustrate the finite identities. They do not test undecidability by simulation.
