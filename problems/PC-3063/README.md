# PC-3063 · Undecidable Bell-sector readout with a fixed rational bulk

**Revision 2.** The [review of #5547](https://github.com/OpenRSI-Foundation/physics-commons/issues/5547#issuecomment-8006840504) identified an ambiguous first deposit that could create an extra reverse edge and a false scalar-shift assertion. Sections 1 and 2 now specify a direct first return, a guarded later return and zero selector weights. See the [revision record](revision.md) for tests and limitations.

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

Use $L\ge2$, with a sufficiently long tape for the input. The following **partial injective** local updates specify the transitions. A pass leaves the checked registers unchanged while moving the head. Each test and write needs only the center and its two neighbors, with boundary information at the ends. Write $r_j$ for the history marker bit at $j$ and $s_j$ for the history symbol there.

* Outward, before processing the simulated marker the control is $R_0(q)$. If the marker is absent at $j$, pass only for $j<L$. At $j=L$ there is no move out of $R_0(q)$ without processing the marker. If present with symbol $a$, compute the machine instruction $(q',a',v)$ with $v\in\{-1,0,1\}$. Write $a'$, move this marker to $j+v$ and take control $R_1(\alpha)$ with $\alpha=(q,a)$. Require an available destination if $v\ne0$. No transition is made for an out-of-bounds move. In $R_1(\alpha)$ pass only if the simulated marker is absent at $j+v(\alpha)$, taking sites outside the tape as absent. A real update is recognizable in reverse by this marker at the indicated offset. The pass restriction always holds at later centers since the updated marker was placed at $i+v(\alpha)$ with $i<j$.
* At $j=L$ combine the outward operation with the right turn. The resulting $R_1(\alpha)$ is immediately renamed $L_0(\alpha)$ at the same site, with no intermediate vertex. In particular a transition that processes the simulated marker at $L$ and stays on the tape turns in that very step. A simulated move to $L+1$ is blocked.
* On the return in $L_0(\alpha)$ pass to $j-1$ only for $j>1$ and $r_j=0$. A deposit requires $j<L$, $r_j=1$, $r_{j+1}=0$ and **blank** $s_j$. Write $\alpha$ in $s_j$ and change $(r_j,r_{j+1})$ to $(0,1)$. For $j>1$ move the head left in control $L_1(q')$, with $q'$ determined by $\alpha$. For $j=1$ instead use the direct turn below. If $r_L=1$ on reaching $L$ there is no deposit and no pass.
* In $L_1(q')$ at $1<j<L$ pass to $j-1$ only when $r_{j+1}=0$. The true deposit from that center is recognizable in reverse by $r_{j+1}=1$ and the saved symbol $s_j$. Subsequent passes are allowed because the history marker is then at least two positions to the right. There is no $L_1$ rule at $L$.
* At the left turn the head stays at $j=1$. In **round 1** combine the deposit and turn in one step $L_0(\alpha)\to R_0(q')$, with the deposit tests and writes above. There is no $L_1$ intermediate vertex and no $L_0$ pass at 1. In **later rounds** turn $L_1(q')\to R_0(q')$ only for $r_1=r_2=0$, without changing the history. At **either** turn, if $q'=q_f$, apply the unitary in §2 as part of the same transition. This includes first-step halting for every $L>1$ accommodating the input.

In reverse the two turn images have $(r_1,r_2)=(0,1)$ and $(0,0)$ respectively. The initial state has $r_1=1$, so neither turn enters it. In the first image $s_1$ restores $\alpha$ and the old $s_1$ must have been blank. In both images $q'$ is known, so the reporter operation can be undone unambiguously. Both turns have support within sites $0,1,2$.

The update and move are one rule. On a change of site move the head flag and its qubit into an empty head slot at the destination. At a turn retain the occupied slot and update its control in place. The wider of the tested and moved intervals has constant size. Use left and right end rules in place of bulk rules there. The controls distinguish the two phases within a direction. The destination position and direction specify the preceding position, including at the turns. The disjoint-image tests and retained $\alpha$ above then make the reverse move unique. If desired each finite pattern of inspected classical registers can be written as a separate partial matrix unit. Omitted data are spectators. This gives a uniform list of forward transitions $T_a$.

Put $h_a=T_a+T_a^\dagger$ and take coupling one for all these terms. A valid initial state generates an unbranched path because each interior snapshot has exactly its stated successor and predecessor, and each endpoint has just its inward neighbor. The simulated marker begins at 1 and moves by at most one per round, so no right boundary problem can arise before round $L$. There are $L-1$ full rounds followed by at most one partial round. On a nonhalting computation the last round may stop early at the right boundary, which only changes the path length by $O(L)$. Denote the number of vertices by $T=2L^2+O(L)$.

At every vertex record $(j,\nu,a)$ where $j$ is the moving position, $\nu$ the direction and $a$ the history marker position. This triple never repeats. In each complete round $r$ the history marker is $r$ on the outward sweep and on the return down through $j=r$, and $r+1$ on the remainder of the return. The last round uses marker $L$ on the outward sweep and reaches at most the first return vertex at $j=L$. For a given return marker $a$, the portions from rounds $a-1,a$ occupy disjoint ranges of $j$. Each individual position of either marker (moving head or history slot) occurs in at most $O(L)$ vertices.

## 2. The sectors and ordinary charges

Entangle an anchor qubit at site 0 with the moving qubit in
$\Phi_\pm=(|00\rangle\pm|11\rangle)/\sqrt2$. The reporter at site 0 starts at zero. At the designated left turn act on anchor and adjacent moving qubit and the reporter by
$$
 I+|\Phi_-\rangle\langle\Phi_-|\otimes(X-I).
$$
This real rational unitary writes the sign in the reporter while preserving each Bell vector. All other moves transport the qubit untouched. For each sign let the sector be the span of the individual snapshots with that sign and the prescribed reporter. Each is invariant under every $h_a$ separately and their orthogonal projectors commute with all terms. The ordinary number charges of the moving head and the two marker species are all one, independently of sign. The clock and tape alphabets do not label additional imposed ordinary charges.

Include separately tunable diagonal local selectors for head position and direction, for the history marker position, and at the boundary for a head at 1 with a prescribed Bell sign against the anchor. These preserve both spaces. Use coupling **zero for every selector** in the tested Hamiltonian. Products of the first selectors isolate individual vertices by the triple property. Adjacent hopping then generates all matrix units within each path, and the boundary sign selectors separate the two paths. Thus these are irreducible sectors for the local term family. Equivalently they are generated by that family from the two specified neighboring-pair preparations. No sector description requires a decision about eventual halting or any solution of a spectral problem. Their tested Hamiltonians are the ordinary path adjacency matrix, so all states in either sector have energy density tending to zero. In particular, the two sign selectors obey
$
 B_+ + B_- = n_1^{\rm head}\bigl(|\Phi_+\rangle\langle\Phi_+|+|\Phi_-\rangle\langle\Phi_-|\bigr)
$
with action zero on head vacancy. In either path this equals the indicator of head position 1, which occurs at $2L-1$ vertices. Equal positive weights on just these two terms would introduce a nonconstant potential. The dephasing calculation below uses the unperturbed path.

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

Run `python -I -B check.py` with NumPy. It checks the position coding of complete sweeps ending at the final blocked deposit, the outward offset identity, the sine dephasing bound and the rational Bell report unitary. These tests illustrate the finite identities. They do not test undecidability by simulation.

Run `python -I -B boundary_check.py` for the [additional tests](boundary_output.txt). They compare incoming local edges against the forward orbit including off-orbit predecessor candidates, exercise first and later reports, and exhibit the reverse collisions for two faulty variants.
