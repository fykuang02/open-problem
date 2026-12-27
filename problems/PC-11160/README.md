# PC-11160 · A logical erasure obstruction at constant time, without a bound on the number of encoded spins

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011160/). **Partial theorem.** Consider a commuting qubit Pauli Hamiltonian with a stabilizer ground space, bounded incidence, check weight and strength. Use independent energy-resolved single-site Pauli baths with rates in $[u,U]$, $u>0$, on all occurring frequencies at the fixed temperature. For a full choice of logical Pauli pairs, form the neighborhood of each pair by taking its joint support and all sites sharing a Hamiltonian check with that support. Suppose every neighborhood has at most $b$ sites and the intersection graph of neighborhoods has a proper coloring by $g$ colors.

Then for any integer $m\ge2$, after time at most
$$
 g\left\lceil\frac{\log m}{-\log(1-\alpha)}\right\rceil,\qquad
 \alpha=\big(e^{-3U}\min(1,u)\big)^b,
$$
the entanglement fidelity for storing one qubit is at most $(1+1/m)/2$, even with an arbitrary outer encoding across **all** the logical spins and global readout. Time is measured in fixed units used for the rates. Both $b$ and $g$ can be constants, while the degeneracy grows exponentially. In particular bounded-weight pairs with bounded site participation suffice by bounded incidence. The supports need not be connected.

This is an obstruction to the requested divergence even for exact ground-space storage without adding perturbations. It applies regardless of the pressure. The point for the analytic-pressure question is that an extensive number of small logical factors cannot be used to amplify constant retention into size-diverging quantum retention by choosing a good ground subspace. A local error on one factor by itself would not prove this. This argument bounds recovery directly instead of using full-system mixing. For context see the [original question source](https://doi.org/10.1103/PhysRevA.91.032303), [mixing in the absence of local redundancies](https://arxiv.org/abs/2611.29689), [cubic-code mixing](https://arxiv.org/abs/2609.39959), [general scale bounds](https://arxiv.org/abs/2612.34269) and the [non-Euclidean example](https://doi.org/10.1038/s41467-024-55570-7).

## 1. A local random logical Pauli with no syndrome record

Take the Hamiltonian as a sum of real multiples of commuting checks with a common prescribed ground syndrome. On a definite syndrome block a single-site Pauli jump changes the syndrome deterministically. Its frequency is determined by adjacent checks, so exactly the corresponding frequency component acts. Its jump intensity is independent of the logical state. The no-jump evolution is scalar on each such block (use no additional coherent Lamb shift, or one scalar on blocks). Thus a ground input, even entangled with a reference, undergoes a classical mixture of Pauli histories. Independent Pauli reservoirs avoid coherent sums over different error types. This reduction also follows by restricting the master equation to the invariant set of syndrome-diagonal matrices.

Generate the histories with independent rate-$U$ proposal clocks for each site and each of $X,Y,Z$, accepting a proposal when its independent uniform mark is below its current rate divided by $U$. A mark below $u/U$ forces acceptance.

Allocate one time unit to each color. For an active logical spin and any of its four Pauli values, use the product of the chosen physical representatives, dropping phases. In its neighborhood require exactly one forced proposal for each nonidentity site factor of the resulting word and no other proposals. For the identity word require none. For neighborhood size $b_i$ and word weight $w$ this event has probability
$$
 e^{-3Ub_i}u^w\ge\alpha .
$$
The four events are disjoint. Thin each by an independent coin to probability $\alpha/4$. Their thinned union is a success with probability $\alpha$ and has a uniform label. It depends only on fresh random numbers. Success events across a color are independent by disjoint neighborhoods. Different time slots are also independent.

During a success, no exterior proposal can read a changed check, since every site of every such check lies in the silent neighborhood outside the word. All word proposals are forced. The complete word preserves every check. Consequently conditional on the set of successes and all outside randomness, one can delete the successful words, simulate everything else with exactly the same acceptance decisions, and reinsert the words as logical Paulis on the initial ground input. This works by time order across slots, even if neighborhoods at different times overlap. Pauli signs disappear on density matrices. In particular success labels are not inferable from later syndromes.

## 2. Domination by flagged erasure

Repeat the color sweep $k$ times. Each logical spin has independently escaped successes with probability $s=(1-\alpha)^k$. Averaging a single uniform logical Pauli replaces that factor by the maximally mixed state and traces it out, also in the presence of a reference. Repetition of the twirl is immaterial.

The actual physical output therefore factors through the product of logical erasure channels with survival $s$, with the erasure pattern given to the next channel. The next channel fills erased positions with maximally mixed qubits, prepares the ground-space representation and applies the remaining physical errors drawn from the conditional history law given that pattern. This simulation can give an upper bound even if an actual decoder could discover the pattern exactly.

When $ms\le1$, one can simultaneously supply $m$ receivers with these marginals. For each logical factor, send it to receiver $j$ with probability $s$ for each $j$, or discard with probability $1-ms$, flagging every missing factor. Route factors independently. Each receiver can perform the postprocessing and the requested recovery. Thus the recovered channel on the stored qubit is $m$-extendible on its output.

For a reference qubit $R$ let $P_j$ be the Bell projector on $R$ and receiver $j$, tensored by identity elsewhere. Then $\|\sum_j P_j\|\le 1+(m-1)/2$. In fact write $P_j=V_j V_j^\dagger$ with $V_j$ inserting that Bell vector. The block Gram matrix has diagonal identity and off-diagonal blocks of norm $1/2$ by contracting the two Bell pairs. Its norm is bounded by the scalar row sum. Testing the joint output on a Bell input proves $mF_e\le 1+(m-1)/2$. Extra storage time cannot improve optimal readout because further evolution can be included in the decoder.

## 3. A checkable analytic class and limitations

For example conjugate a system of independent field spins and an arbitrary number of free qubits by a fixed-depth geometrically local Clifford circuit. Use one fixed nonzero field magnitude $J_0$ and a limiting field-spin density $\nu$. The limiting log partition function per spin is $\log 2+\nu\log\cosh(\beta J_0)$, analytic at every finite real $\beta$. The conjugated free pairs satisfy the neighborhood hypotheses. The physical baths need not act as independent logical noise in the conjugated frame. More generally one can schedule different representatives in different slots. If disjoint-neighborhood attempts per slot give every factor a total success probability budget $\sum_t\alpha_{it}\ge\log m$, the same guarantee holds by independent thinning and $\prod_t(1-\alpha_{it})\le1/m$.

The theorem assumes a **full** logical basis of this type. A protected sector left outside that basis could store the target. Analyticity does not establish such local representatives, and bounded logical pairs can already signal instability to static perturbations. The thermal obstruction covers arbitrary readout subcodes but supplies no general transition criterion or claim about noncommuting perturbations.

The [check](check.py) enumerates Pauli twirls, tests the Bell-projector norm for small $m$ and compares the explicit routed marginals to independent survival flags. See [output](check_output.txt) and [record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
