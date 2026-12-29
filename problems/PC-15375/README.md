# Exact two-step decoherence and a third-step crossing before uniform local equilibration

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-15375](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15375). In a local random unitary chain, one fixed growing-history rule gives an overlap crossing at layer three with probability tending to one. This holds even if **any ten percent of the Born mass** can be removed at each length. The unmeasured state takes at least order $\log N/\log\log N$ and at most order $\log N$ layers to equilibrate uniformly on single sites under the criterion below. Both conclusions concern the same realizations.

## Fixed definitions and preparation

Take $N=32m$ qubits on a periodic chain. Apply alternating even- and odd-bond perfect matchings, each gate independent Haar on $U(4)$. One layer is one time step. The entire realization may be sampled at the start. This is closed driven dynamics. No measurements are performed in the actual evolution.

In each length-32 cell take site 8 as a history site, numbering from zero. Pair sites 5 through 11 with sites 15 through 21 in order into Bell pairs. All other qubits start in $|0\rangle$. This is a pure bounded-depth preparation from a product, with entanglement bounded across any one interval uniformly in $N$. The reduced state on the seven sites around each history site is precisely tracial. There are also many pure sites. These features are intentional.

For the histories use the complete projective measurement of all $m$ history-site $Z$ bits after each layer. With $P_z$ the joint projector for an outcome word and $U_j$ the layers, the length-$L$ history vectors are
$$
 b_{\mathbf z}=P_{z_L}U_L\cdots P_{z_1}U_1|\psi_0\rangle.
$$
Use their squared norms as probabilities. For each $L$ permit an arbitrary set of nonzero histories of total mass at least 0.90. Define $G_L$ as the **minimum** over these sets of the maximum absolute normalized inner product of distinct vectors (zero if no pair). Use the first $L$ with $G_L>0.30$ as $t_{\rm end}$. Our result also holds without deleting histories.

Define $t_{\rm loc}$ by the first integer $t$ for which every one-site marginal of the **unmeasured** state is within trace distance $0.1$ of $I/2$ throughout $[t,t+N^2]$ at integer times. The bounds also hold for the first simultaneous entrance alone, or with any fixed polynomial persistence horizon. This is a uniform local criterion, distinct from an average over sites or the relaxation of only the observed spins.

## 1. Overlap onset

For $L\le3$ the Heisenberg projectors obtained by pulling the individual measurements back to time zero have supports within the seven-site windows, since one layer expands a support by at most one site on either side. A history Gram entry is an initial expectation of the corresponding ordered product, since the common final evolution cancels. The windows are disjoint with product tracial marginal. Therefore the Gram matrix is exactly a tensor product of single-window Gram matrices, with independent gate data. The normalized overlaps and Born weights factor accordingly.

At length one, orthogonality is automatic. At length two, different last outcomes give zero, and for identical last outcome $b$ but different first outcomes $a,a'$ a single-window Gram entry has the form
$$
 \tau(P_{a'}(1)P_b(2)P_a(1))=0
$$
by cyclicity of the normalized trace and orthogonality at step one. This is exact for every gate choice. In particular the first possible kinematic comparison at length two always passes.

At length three consider the following reference gates in one window. Leave the history site alone in layer one, act by a Hadamard on it in layers two and three, and take identity on the other legs. These choices are allowed two-qubit matrices. Each of the eight histories has weight $1/8$. Within each of the four pairs indexed by the first and last bits, the two middle outcomes yield vectors identical up to sign. Indeed the intervening amplitudes are the products of two Hadamard entries for the same initial and final indices, of modulus $1/2$. In the tracial purification the first index also labels an untouched reference.

By continuity in a fixed number of gates there is an open neighborhood with all eight weights above $0.10$ and all four paired normalized overlaps above $0.30$. It has fixed Haar probability $p_*>0$ independent of $m$. If just one window is in this neighborhood, pair the full histories by keeping the histories at every other window fixed and changing the middle bit at this window. The normalized overlap of each pair exceeds the threshold. Avoiding every pair would require discarding weight at least
$$
 \sum_{\rm other\ histories}p_{\rm other}\sum_{a,c}
  \min\{p_{a0c},p_{a1c}\}>0.40 .
$$
Thus even the optimal permitted deletion fails. Independence gives
$$
 \Pr(t_{\rm end}=3)\ge1-(1-p_*)^m.                       \tag{1}
$$
The full history count does not saturate earlier. Almost surely all words up to length three have positive weight by the same example and the zero-set property of a nontrivial real-analytic function on the connected gate manifold. The criterion used in (1) only requires the overlap test.

## 2. Uniform local thermalization takes a growing time

**Lower bound.** Select site 27 in each cell. For an integer $T$ require each of the first $T$ gates touching that site to be within operator norm $1/(4T)$ of identity. All other gates are arbitrary. Telescoping the state vector against the evolution with those gates removed gives norm difference at most $1/4$ at every time up to $T$. The selected site would have remained pure in the removed evolution. Its trace distance from the tracial state is therefore at least $1/4$ in the actual evolution.

In local exponential coordinates on the 16-dimensional unitary group, normalized Haar measure has a smooth strictly positive density near the origin. The event thus has probability at least $(cT^{-16})^T$ for a fixed positive $c$. These events use disjoint gates at different selected sites, even when the long-time causal cones overlap. At $T=\lfloor a\log N/\log\log N\rfloor$ with $0<a<1/16$ the expected count grows as $N^{1-16a+o(1)}$, so independence gives at least one such site with probability tending to one. Hence $t_{\rm loc}>T$ with that probability.

**Upper bound.** Let $S_A$ swap the two copies of qubits in a subset $A$. The purity of $A$ is its two-copy expectation. Under backward Haar averaging across a bond with one endpoint in $A$ the swap pattern becomes a sum of the two patterns in which both endpoints are outside or both inside, each with coefficient $2/5$. Indeed the two-copy twirl on that bond projects onto the span of identity and full bond swap. Both inner products of a one-end swap with these basis elements are 8 in unnormalized trace, and the basis Gram matrix has diagonal 16 and off-diagonal 4. Equal endpoint bits are left unchanged. This is the usual purity calculation of [Nahum, Vijay and Haah](https://arxiv.org/abs/1705.08975).

The function
$$
 h(A)=\frac{2^{|A|}+2^{N-|A|}}{2^N+1}
$$
is fixed by every such replacement by direct substitution. Initial purities and $h$ agree for the empty and full sets and differ by at most one elsewhere. In two consecutive layers every nonconstant pattern meets an active boundary or has become constant. If there was no boundary in the first matching the pattern stayed unchanged, and the second matching contains a boundary. Thus the surviving coefficient sum on nonconstant patterns decreases by a factor at most $4/5$ every two layers. For each site $j$,
$$
 \mathbb E\,\operatorname{Tr}\rho_j(t)^2-\tfrac12
 \le (4/5)^{\lfloor t/2\rfloor}+\frac{3}{2(2^N+1)} .
$$
For a qubit the excess purity equals twice the squared trace distance to $I/2$. Markov's inequality and a union bound over sites and the $N^2+1$ times prove $t_{\rm loc}\le\lceil40\log N\rceil$ with probability tending to one. For a larger polynomial horizon increase the constant. No independence between these time tests is used.

Combining the two events and (1) by a union bound proves $t_{\rm end}/t_{\rm loc}\to0$ in probability. This proof leaves a $\log\log N$ factor in the thermalization scale.

## Interpretation

The separation uses a growing set of sparsely placed history probes, initially purified by nearby partners, and a uniform all-site thermalization time sensitive to rare slow sites. It does not establish such an ordering for a typical single spin, macroscopic density projectors, or a fixed time-independent chaotic Hamiltonian. The overlap concerns histories and need not signal a measurable revival of unconditioned local observables.

[Issue #7545](https://github.com/OpenRSI-Foundation/physics-commons/issues/7545) and its [analysis](https://github.com/Schuture/physics-commons-solutions/blob/8fdcc8f5dba0dafd5e702f7fbf4173e25deae973/swarm/PC-015375/solution.md) compare individual finite Hamiltonian chains and emphasize the length-two floor. Here the actual second-step Gram matrix is diagonal, and a large-system probability theorem compares the third step to a diverging relaxation time. See [Riedel](https://arxiv.org/abs/2506.15663), [Strasberg and Schindler](https://arxiv.org/abs/2310.06755) and [Strasberg et al.](https://arxiv.org/abs/2601.19703) for the background on branch definitions, long histories and records.

Run **python -B -I -X utf8 check.py** with NumPy. [Checks](check.py) test the two-step trace cancellation, the successful three-step patch, and the purity recursion. [Output](check_output.txt) · [Research record](log.md).
