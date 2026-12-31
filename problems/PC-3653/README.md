# PC-3653 · An all-cut bound in a shrinking neighborhood of dual unitarity

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003653/) · [related result #7539](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7539/)

**Partial result.** Use the Néel right influence matrix and the folded input/output order of [Chen, #7539, §1](https://github.com/Schuture/physics-commons-solutions/blob/a78145411458d32c022b0dbea9484c31a032eff0/swarm/PC-003653/solution.md). Write $J=\pi/4-\epsilon$, $J_z=\pi/4+K$. Uniformly in real $K$, $t\ge2$ and all temporal cuts, including cuts inside a time step, we get
$$
 S\le C\min\{t,(1+t^2|\epsilon|)\log(2+t)\}.
$$
In particular the logarithmic bound holds throughout $|\epsilon|\le A/t^2$ for each fixed $A$ with a constant depending on $A$. This supplies a growing-time bound. It does not give the requested fixed open set away from the solvable lines or a Lean proof.

### 1. A history expansion

Truncate the bath at an even site beyond $4t+4$. Removing later gates outside the past cone of the outputs does not change the channel (pull back output observables through the unitary circuit). Keep all gates within this finite bath with an open outer end. There are $G=O(t^2)$ gates on one branch. Treat the $t$ exposed inputs as separate qubits, each emitted output stored permanently. The resulting map from input to outputs and final bath is an isometry with a fixed initial product bath. Its unnormalized Choi matrix after tracing the bath, arranged into temporal legs, is the tensor $F$. Rescaling it does not affect entropy.

Up to a common phase each gate is a sum of two monomial maps. One swaps and attaches a phase $e^{-iK ZZ}$ and a factor $\cos(2\epsilon)$ on antiparallel inputs, otherwise just the phase. The other does not swap and attaches $i\sin(2\epsilon)e^{-iK ZZ}$ on antiparallel inputs, otherwise zero. Set $b=|\sin(2\epsilon)|$. For a fixed set of $k$ nonswaps, each computational-basis input is sent along a permutation of the wires, with amplitude at most $b^k$ in modulus, hence the same bound in operator norm. All other local factors have modulus at most one. In the all-swap wiring each exposed input goes to a distinct bath wire. Each temporal output comes from an initially zero even site. Neither path reaches the distant boundary.

### 2. Nuclear norm at any cut

Call a reference wire special if it participates at a nonswap on either branch. For a pair of histories with $k$ nonswaps in total there are at most $2k$ such wires. On nonspecial wires, values follow the reference paths even when crossing a special wire. All inputs on nonspecial wires must have equal ket and bra values by the final trace. Nonspecial outputs are fixed. Fix the two bits of every special input, with at most $4^{2k}$ choices. The final trace conditions on the special wires and their output values are then fixed as well, since values can move only among special wires.

The resulting tensor factors over the remaining input legs. To see this, each gate on two nonspecial paths has at most one variable input because the exposed inputs move in parallel on distinct right-moving rays. A gate touching a special wire has at most one unfixed bit. Thus each gate weight is a scalar or a function of a single variable. Each free folded input has two diagonal components. The resulting product tensor has Euclidean norm at most $2^{t/2} b^k$, which also bounds its nuclear norm across any temporal cut. Summing by the triangle inequality gives
$$
 \|F_{\rm cut}\|_*\le 2^{t/2}(1+16b)^{2G}.
$$
This count allows arbitrary phases on the special paths, including their interactions with many unfixed input bits.

### 3. Lower bounding the normalization

A history with $k$ nonswaps changes at most $2k$ of the originally zero output wires. Let $r=\lceil 4eGb+2\rceil$. The operator norm of the isometry projected onto output weight greater than $2r$ is bounded by
$\sum_{k>r}\binom Gk b^k\le\sum_{k>r}4^{-k}<1/2$.
For each basis input at least $3/4$ of the diagonal output probability therefore lies on at most
$D_r=\sum_{j=0}^{\min(t,2r)}\binom tj$
strings. Summing squares of the diagonal Choi entries gives
$\|F\|_2\ge(3/4)2^{t/2}/\sqrt{D_r}$, with unnormalized Frobenius norm. Use the order-$1/2$ Rényi upper bound on von Neumann entropy,
$S\le2\log(\|F_{\rm cut}\|_*/\|F\|_2)$,
and $\log D_r\le C(1+Gb)\log(2+t)$. The elementary dimension bound $S\le t\log4$ completes the proof.

In the narrower regime $Gb\ll1$, one can also subtract the all-swap product. Its norm is at least $2^{t/2}|\cos(2\epsilon)|^{2G}$, since every diagonal input survives. The other terms cost at most $2^{t/2}[(1+16b)^{2G}-1]$ in nuclear norm. The triangle inequality then gives $S=O(Gb)$ uniformly, so the maximum entropy tends to zero for $t^2|\epsilon|\to0$. No exchange of a fixed-time expansion with an infinite-time limit was made.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
