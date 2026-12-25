# PC-13255 · The fastest loss of spatial records in a nearest-neighbour qubit chain

**Partial result.** In a one-dimensional open chain, a layer consists of disjoint nearest-neighbour unitaries. A window is an interval of at most $w$ sites or a subset thereof. A record is a nonconstant common measurement outcome obtainable perfectly in disjoint windows. A window is thermal when its density matrix is exactly maximally mixed, the infinite-temperature Gibbs test.

Starting with widely separated **one-site copies** of a balanced branch bit, the earliest possible loss of all common outcomes in two windows is precisely
$$
d_*(w)=\lfloor w/2\rfloor+1
$$
layers. The bound can be attained while every individual window remains thermal throughout and the final state is exactly thermal on **all unions of two windows**. The number of initial copies and $w$ may grow. A spectator permits arbitrary ordering of record loss and single-window thermalization after preparation. Local visibility of the earlier phase can still be delayed by a time proportional to the entire record span, even with no common outcomes left.

[The question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013255/) concerns unitary equilibration. [Qian and Yu, #4232](https://github.com/OpenRSI-Foundation/physics-commons/issues/4232), [proof §§1–4](https://github.com/QingyunQian/OpenProblemHunter/blob/5054f7f22bd2a936bdff5de79769e34b14ff9948/problems/PC-013255-record-clocks/proof.md), already show nonordering and independent dephasing response using an autonomous nonlocal Hamiltonian. We adopt their operational definitions and seven-cycle code. The new issue is the geometric cost under strictly local gates. Here dynamics is scheduled and time dependent, with no measurements, fresh inputs or feedback in the uninterrupted run. We make no claim about an autonomous finite-range Hamiltonian. Background includes [Riedel on spatial redundancy](https://arxiv.org/abs/1608.05377), [his later formulation](https://bpfoundations.org/qw2/2025_Riedel_Wavefunction_Branches_Demand.pdf) and [Strasberg on records and histories](https://arxiv.org/abs/2610.09845).

## A causal lower bound

[Challenge #2921](https://github.com/OpenRSI-Foundation/physics-commons/issues/2921) points out that thermal correlations may persist at fixed distance. We use the infinite-temperature reference throughout and prove the required product property on pairs separately from testing individual windows.

An initial one-site readout can be transported to a later time by forward conjugation of its POVM. After $d\ge1$ layers its support fits in $2d$ consecutive sites, since the first layer yields at most two and each subsequent layer adds at most one at each end. Two initially distinct copies separated by more than $2w$ therefore remain jointly readable in disjoint windows whenever $2d\le w$. This argument does not assume Clifford dynamics or a special state.

## Construction at the bound

Use $r\ge3$ insertions among a background chain of $7B$ qubits, arranged in order as seven rows each of length $B$. A column consists of the seven qubits in a fixed position in their rows. Prepare each column in the seven-cycle graph state $G$, obtained by applying controlled signs on cycle edges to seven plus states. Reserve insertions only well inside the first row, at least $10(w+1)$ sites from one another and row boundaries. Choose $B$ large enough for this layout, for instance $B=20(r+3)(w+1)$. Prepare the inserted qubits together in
$$
R_+=(|0^r\rangle+|1^r\rangle)/\sqrt2 .
$$
All this is a pure state obtainable from a zero product using only nearest-neighbour gates. One may create the column states contiguously in parallel and the cat by a CNOT sweep, then route the qubits by adjacent swaps. The erasure clock starts **after** preparation.

We recall the code property from #4232. $G$ and $G'=Z^{\otimes7}G$ are orthogonal with identical maximally mixed one- and two-qubit marginals and vanishing cross reductions there. Indeed a nonzero expectation of a Pauli $X^a Z^b$ requires $b=Aa$ modulo two for cycle adjacency $A$, by shifting the graph-state sum. For $a$ supported on one or two sites some exterior neighbour meets exactly one flipped vertex. This forces total Pauli weight at least three for a nonidentity stabilizer (for one flip both neighbours are required). For a cross term one needs $b+\mathbf1=Aa$, impossible if the operator's support and its neighbours cover at most six sites. This also proves orthogonality by testing identity.

At layer one use each record's right-hand neighbour as a key, controlling a CNOT targeting the record. At every subsequent layer move the record one position left and the key one position right by disjoint SWAPs. Stop after $d_*$ layers. At depth $d\ge1$ the two carriers from a record initially at $x$ are at $x-d+1,x+d$, of interval length $2d$. As long as this fits in a window their parity gives the bit exactly.

Here is the full reduced-state calculation, including the qubits swept past. Pull any one or two windows back through the SWAP permutation. Each selected wire moves by at most $w+1$ sites. To obtain the marginal after a CNOT one may include both of its inputs whenever either output is selected, and trace unused outputs afterwards. All background inputs from one window consequently lie within a length $w+2(w+2)$ interval and meet any column at most once. Thus the union sees at most two qubits per column, and those inputs are exactly independent fair qubits by the code property. The windows touch at most two insertions because of the spacing. Since $r\ge3$ the cat reduces there to a common fair **classical** bit $S$. Every reduced output is therefore diagonal, with independent background bits and the selected parts of the pairs
$$
(S\oplus K_i,K_i)
$$
for independent fair $K_i$. This is an equality of density matrices, so it controls arbitrary measurements.

A single window sees at most one such pair, which is uniform, hence is thermal throughout. At $d_*$ each window sees at most one carrier per pair. If two windows together complete a pair they both meet the same insertion and no other. Otherwise they see at most one carrier from each of at most two pairs, independently uniform even conditional on $S$. Hence every union of two disjoint windows is maximally mixed. The argument also works for $w=1$. A product state across the windows gives independent local outcomes, precluding a shared random label. This establishes the sharp bound.

## Scheduling single-window thermalization

For $w\ge3$ add one spectator insertion with the same spacing, and replace one unused background column by a purification shared with this spectator,
$$
\sqrt{(1+b)/2}\,|0\rangle G+\sqrt{(1-b)/2}\,|1\rangle G',
\qquad b=1/4.
$$
Choose its column away from all moving wires. This is preparable from product using a biased rotation and seven controlled signs with local routing. On any tested windows the spectator behaves initially as an independent biased bit by the cross reduction above. First use its left and right neighbours as keys in two successive CNOTs targeting the spectator. Then move both keys outward by one site per layer, leaving the spectator fixed. Stop with each key at distance $w$ from it. At every stage its joint classical deviation from uniform is the single parity term of bias $b$ on the spectator and all keys used so far. A reduced marginal sees this term precisely when it includes the entire parity support.

Until the parity span exceeds $w$, some window is thus at trace distance $b/2$ from thermal. With two keys the interval length after $u$ outward steps is $3+2u$. At the first layer it exceeds $w$, every single window becomes thermal and stays so. Once each key is at distance $w$, all pair unions also miss part of this parity. These operations and record masking occupy disjoint neighbourhoods, so the two completion times can be scheduled independently by starting the two procedures sufficiently late. In particular they may coincide, or either may precede the other by arbitrarily many layers.

After the record-loss time, every joint two-window state is at least $(1-b)I/d_{\rm joint}$ in positive order, since the spectator parity is the only possible deviation. This precludes any perfectly common nonconstant outcome. Indeed in the uniform component any two nonzero local effects have positive joint probability. For an approximate test with each binary decoder erring at most $\delta\le1/2$ against a common fair bit, their actual disagreement is at most $2\delta$. Each actual output probability lies within $\delta$ of $1/2$. If a parity term is present entirely within one window the two windows are independent. If it straddles both, the marginals are uniform. In either case disagreement is at least $(1-b)(1/2-2\delta^2)$. Thus small-error balanced records cannot survive by using the spectator. A single current branch label during the initial epoch does not require continuing subdivision.

## Recoherence test and its separate scale

Return to the version without spectator. Compare the actual state with the same circuit after once dephasing the original record. At the start the dephased cat is the equal mixture of $R_+$ and $R_-=(|0^r\rangle-|1^r\rangle)/\sqrt2$. Their marginals coincide whenever even one record is missed. For initial endpoint distance $S_0$, a final $w$-window cannot distinguish the runs if $w+2t<S_0+1$, since its backward cone misses an endpoint. This can exceed $d_*$ by an arbitrarily large factor. An idle plateau after masking can keep all pair unions thermal and the local response zero for arbitrarily long.

For completeness a local recovery experiment can attain the span order. Choose the insertions with $S_0=\Theta(B)$ and reserve a background column untouched by the masks. Reverse the masking, collect the cat qubits contiguously by swaps and undo the cat preparation. The two signs become a control bit 0 or 1 with the remaining cat inputs zero. Collect the reserved column and, controlled by this bit being 1, undo its graph preparation. Then restore the cat encoding, routing and masks. The actual final state is unchanged. In the dephased run the reserved column is $G$ half the time and all zeros otherwise. Testing zero at any of its sites gives $3/4$ versus $1/2$. Omitting the controlled operation gives zero response. The uninterrupted paths can even agree at each gate boundary by retaining the same routing and any unconditional gates. For instance a control-dependent sign $(-1)^{cxy}$ uses controlled phases by $\pi/2$ on $x,y$ and by $-\pi/2$ on $x\oplus y$ since $2xy=x+y-(x\oplus y)$. Compute and undo the parity by the same CNOTs in both versions. Controlled Hadamards already use two qubits.

The collection and restoration cost $O(B)$ parallel layers. Within the first row, in each odd and even alternating bond layer swap adjacent background-before-record inversions to move the chosen records left. To see the linear cost, number records in order. A required crossing of record $j$ with background wire $i$ (numbered from the right) can wait only for crossings involving earlier records or earlier background wires between that pair. Once those have occurred the pair is adjacent and crosses within two layers. Induction bounds the crossing layer by $2(i+j)$. The seven reserved wires can then be routed sequentially in $O(B)$ more layers. The intermediate recovery procedure may temporarily restore records and spoil thermal marginals. The final visibility claim concerns the readout after restoration only. Global branch vectors always stay orthogonal.

## Checks

Run **python -I -B -X utf8 check.py** for [output.txt](output.txt). The script verifies the graph reductions by signed integer sums and enumerates one- and two-window mask distributions at widths 1 through 9. These are finite checks of a scheduled local mechanism, with no inference about typical chaotic dynamics.
