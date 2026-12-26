# PC-13378 · Two rigorous regimes for simultaneous Sweep

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013378/). Partial result for the full periodic model with unit stars and plaquettes. Write $\beta=1/T$, $Q=256$, $C=81Q^6$ and
$$
 u=5\max\{e^{-\beta},(\beta h_x)^{1/4}\}.
$$
For the specified straight loops the covariance tends to **one** if $Cu<1$ and $12\beta h_z<1$. It tends to **zero** if $36^2(e^{2\beta}-1)<1$, for any fixed nonnegative fields. These very conservative open regions (relative to the parameter domain) allow both fields to be positive. The first gives weak fields at each sufficiently low fixed temperature. It is not uniform as $T\downarrow0$ at fixed positive fields. I do not locate the transition or cover the whole numerical suppression region.

The starting points are the diagnostic of [arXiv:2607.00134](https://arxiv.org/abs/2607.00134) and the multiscale decoder method of [Kubica and Preskill](https://arxiv.org/abs/1809.10145). Here the probabilistic input is derived for the quantum Gibbs state itself. In particular the argument does not drop the star term or assume independent link noise. Compare [arXiv:2610.27939](https://arxiv.org/abs/2610.27939).

## 1. Local probability bounds without commuting the Hamiltonian

The readout law equals sampling the initial Gibbs diagonal in the $Z$ basis and doing the entire algorithm on that binary string. The syndrome projections are diagonal, and each conditional correction permutes strings, so the diagonal at the end never uses an initial coherence.

Expand the trace of the exponential in ordered events, adding scalar shifts so that the generators are
$A_v,\ I+B_p,\ h_x X_e,\ h_z(I+Z_e)$.
All matrix elements are nonnegative. A closed history has consistent net flip parity and its initial string is uniform on the affine set satisfying all diagonal checks at their respective times. An initially negative plaquette requires either absence of its check event or at least one incident single-edge flip event, since stars leave it invariant.

For prescribed absences on $a$ plaquettes, prescribed occurrences of $b$ distinct single-edge flip labels and $d$ distinct longitudinal labels, the probability is at most
$$
 e^{-\beta a}(\beta h_x)^b(2\beta h_z)^d . \tag{1}
$$
Indeed deleting the absent generators loses the scalar factor and can only reduce the unshifted partition function. The latter is nondecreasing in every positive Pauli coefficient: differentiate inside the trace, and for a $Z$-type term use the $X$ basis where its matrix is a permutation and the exponential is entrywise nonnegative. For an $X$-type term reverse bases. For each required label count one marked occurrence (overcounting is harmless). Between the marks resum the deleted-generator model, meaning the Hamiltonian containing all allowed terms. By trace Hölder the absolute trace with $b+d$ insertions is bounded by its partition function times the product of insertion norms: the exponentials for intervals of length $s$ have Schatten exponents $\beta/s$. Ordered simplices and all mark orders give $\beta^{b+d}$. This proves (1).

For $m$ specified negative plaquettes, assign one of five witnesses per plaquette. Each flip can witness at most four. By (1) the joint probability is at most $u^m$ in the stated low-temperature regime.

The set of longitudinally marked edges has a winding cycle with probability at most $L^3\sum_{l\ge L}(12\beta h_z)^l$, by enumerating simple cycles. Otherwise the standard flat sign change across a transverse seam with odd $z$ holonomy can be modified by a vertex gauge transformation to vanish on every marked edge: integrate its restriction along a spanning forest, using zero circulation on cycles. Translating initial strings by this flat cochain pairs admissible strings of the same weight. It leaves syndromes and all corrections unchanged, reversing each individual winding readout. Hence both means vanish in the limit.

## 2. Clearing a locally sparse syndrome

Use the lower endpoint of each positive-coordinate dual edge as anchor, with periodic sup distance. Degree is even by the cube identity. An isolated even configuration in a small lifted box stays in its endpoint box: the two other sides of each selected square lie in that box. The minimum coordinate sum of occupied anchors rises by at least one every nonempty round. A minimizing anchor has no incoming edge and therefore exactly two outgoing ones, which are removed, and new edges have larger sum. The boundary update preserves evenness. An anchor box of diameter $6s$ clears within $3(6s+1)+1\le22s$ rounds for $s\ge1$.

A level-zero chunk is a single edge. A level-$j+1$ chunk is a union of two disjoint level-$j$ chunks with union diameter at most $Q^{j+1}$. Consider a purely geometric removal procedure on the initial set. At stage $j$, $s=Q^j$, group residual edges by anchor steps at most $100s$ and remove all components of diameter at most $6s$. Initially every residual edge belongs to a level-zero chunk. If the property holds at $j$, from any surviving anchor there is another in its component at distance greater than $2s$ and at most $102s$, by the first exit along a chain. Their level-$j$ chunks are disjoint and together have diameter at most $104s$, proving the next property. The chunks can use original edges removed earlier.

For scales $s\le L^{2/5}$ and large $L$, each removed component lifts consistently and has even degree since the residual is even and distinct components cannot share a vertex. Run its evolution alone. It cannot interact with any component removed at the same or a later stage before it clears: initial separation exceeds $100s$, and the rule has anchor dependence radius at most two per round (twice $2\cdot22s$ plus the local margin is below $100s$). Applying this pairwise up to the earlier clearing time shows by induction in time that the superposed independent histories give the actual update.

Take $m=\lfloor(2/5)\log_Q L\rfloor$. The probability of a level-$m$ chunk is at most
$$
 3L^3 u^{2^m}\prod_{j=1}^m (81 Q^{3j})^{2^{m-j}}
 \le 3L^3(Cu)^{2^m}.
$$
In an ordered binary witness tree use the first leaf as representative. At each split count possible second representatives within the parent's diameter, including three orientations. Leaves must be distinct for the probability estimate. The geometric series for $j2^{-j}$ sums to two. Thus with probability tending to one there are no residuals at stage $m$ and all defects clear before $\lfloor\sqrt L\rfloor$. Two parallel products then agree exactly by flatness. Together with the mean bound this proves the first limit.

## 3. High-temperature bound uniform in the onsite fields

Each output is a diagonal sign function on a tube of radius $O(\sqrt L)$ by locality. Denote the two functions by $F,G$. Their support distance is linear in $L$. For $K=-H$, use two copies with exponent $\beta(K^{(1)}+K^{(2)})$ and insert $(F^{(1)}-F^{(2)})G^{(1)}$ to obtain the covariance. Expand only the check interactions (stars and plaquettes), keeping all onsite fields exact. Each check label inserts the sum over copies, norm two.

Group words by their set of present check labels. Connect intersecting checks. If no connected component joins the two supports, swapping copies on the union of the first support and all components meeting it negates the insertion and preserves the evolution for each such word. To bound the rest, classify by the **entire collection** of bridging components. For a fixed nonempty proposed collection enforce presence of its labels, forbid all other labels touching them and allow arbitrary labels elsewhere. To impose that the collection is complete, use inclusion-exclusion over additional bridging components. Equivalently, the indicator that at least one bridge is present is the alternating sum over nonempty subsets of actual bridging components. Each summand now requires only the listed components to be present and isolated.

Resum all unrestricted labels into the background. Its two-copy partition function is bounded by the full one by the same coefficient monotonicity as above. Hölder with insertion norm at most two and summation over positive multiplicities for each required label bound each normalized summand by $2(e^{2\beta}-1)^k$ for $k$ required labels in total. A check meets at most 36 checks counting itself. A depth-first spanning-tree walk bounds the number of connected $k$-sets by $4L^3 36^{2(k-1)}$. Each bridge has size at least $cL$ for a fixed $c>0$ at large size. Dropping mutual exclusions in the resulting nonnegative bound gives
$$
 |\mathrm{Cov}|\le 2\left[\exp\left(4L^3\sum_{k\ge cL}
 (36^2(e^{2\beta}-1))^k\right)-1\right]=o(1).
$$
The finite check below exhausts the cycle space of a rectangular box, including simultaneous overlapping square updates. It tests the deterministic part only.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
