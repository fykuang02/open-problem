# PC-6337 · A macroscopic code with a thermal activation front and a shallow Gibbs mixture

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006337/)

**Scope.** Under the stated lifetime test with a specified local thermal dynamics there is a counterexample even with a primitive detailed-balance bath, fixed rates for allowed jumps and code distance $L$. The qualification about the dynamics matters. A facilitator is part of every data coupling. This gives no protection theorem under arbitrary additional single-site baths, nor does it answer a definition requiring robustness to changes of bath. The delay is kinetic and depends on ground-state initialization.

## Model and equilibrium

Use the square $L\times L$ torus, one qubit per edge with the usual $X$ stars $A_v$ and $Z$ plaquettes $B_f$, and one two-state flag per vertex with $n_v=|1\rangle\langle1|$. Put
$$
 H=-J\sum_v A_v-J\sum_f B_f+\Delta\sum_v n_v,\qquad J,\Delta>0 .
$$
The torus has ordinary lattice locality. For a box embedding one can fold each cyclic coordinate into two layers (a cycle as the perimeter of a unit-width ladder for even $L$), with a bounded number of spins per cell and bounded interaction range. The code has two logical qubits, with all flags zero. Fix one logical qubit to encode one.

Here is a direct equilibrium circuit count, in the spirit of [Hastings](https://arxiv.org/abs/1106.6026). For each check $S$ expand its Boltzmann factor up to a scalar as
$$
 (1-q)I+q(I+S),\qquad q=\tanh(\beta J).
$$
For a Bernoulli subset of included checks the product of the selected factors $I+S$ is proportional to the joint plus projector. Its normalized trace relative to the whole data space is one, doubled for all stars present and independently doubled for all plaquettes present. These are the only dependencies by connectedness of both primal and dual graphs. The Gibbs mixture thus reweights the product law by at most four after normalization. Flags are independent.

At any fixed finite $\beta$, with probability at least $1-4L^2 q^{(2r+1)^2}$ every vertex has an omitted star within square radius $r=\lceil\log L\rceil$ for large $L$. Take a breadth-first forest rooted at all such holes (all omitted stars), with one parent edge per included vertex and depth at most $2r$. The normalized projector for this subset is an equal mixture of uniform positive superpositions on orbits of included stars acting on classical strings satisfying the included plaquettes. This follows by averaging the star permutation group. Select one representative per orbit with zero parent-edge bits, possible and unique by recursion from the roots.

Start with that product string. Put each parent-edge qubit in $|+\rangle$, storing its child's independent star bit. Into each non-tree edge XOR the two endpoint bits, using zero at roots. Next, from the deepest layer towards the roots, XOR the parent vertex bit into each child's edge bit. Each edge now records the original bit flipped by the two endpoint controls. The circuit implements precisely the orbit sum. Degree is bounded, so each layer costs constant depth by coloring disjoint gates. Dropping the exceptional subsets and renormalizing costs at most $8L^2 q^{(2r+1)^2}$ in trace norm. This proves the mixture criterion at depth $O(\log L)$.

## A primitive local thermal evolution

Choose a breadth-first spanning tree of the vertex torus from a single seed $o$. The underlying couplings can be specified by these fixed nearest-neighbor arrows, with no slow prefactor. Take the following Hermitian bath operators:
* flag $X_o$, and $n_{\mathrm{parent}(v)} X_v$ on each other flag;
* $n_v X_e$ and $n_v Z_e$ on each edge assigned to one of its endpoints $v$.

For each operator $C$ use its components $C_\omega$ raising the energy by $\omega$ as Lindblad jumps with rates $\min(1,e^{-\beta\omega})$, and the Hamiltonian commutator. Spectral splitting stays within constant radius because only adjacent commuting terms change. Opposite components are adjoints, with rate ratio $e^{-\beta\omega}$. Inserting $\rho_\beta C_\omega=e^{-\beta\omega}C_\omega\rho_\beta$ pairs their gain and loss terms, giving Gibbs stationarity and reversible dissipative part. All allowed rates are bounded below at fixed temperature.

The jump algebra contains both matrix units for the seed flips, hence the full seed algebra. If it contains a parent algebra, multiplication and summation with its matrix units strips the nonzero projector from either child flip. Induction gives all flag matrices. Summing energy components and stripping flags then gives both Pauli generators per edge. This also proves primitivity: for a peripheral Heisenberg eigenoperator $U$, taking the faithful stationary expectation of
$\mathcal L^\dagger(U^\dagger U)-\mathcal L^\dagger(U^\dagger)U-U^\dagger\mathcal L^\dagger(U)$
gives zero. The expression is a sum of positive commutator squares against the jumps. Thus $U$ commutes with the full algebra and is scalar. Boundedness excludes peripheral Jordan blocks. The model has no permanently isolated logical subsystem.

## Ground-start lifetime

From any logical input with a reference, the evolution is a mixture of flag trajectories and Pauli error histories. Indeed the flag values and stabilizer syndromes are definite along each jump path. The no-jump generator acts by scalars in each such sector, and an allowed data jump acts by a Pauli. The flags therefore follow an autonomous classical process with rate at most one per vertex. For comparison with the kinetic idea see the [open East model](https://arxiv.org/abs/2010.15304).

Set $h=\lfloor L/8\rfloor$. Activation at distance $h$ requires ordered rate-one attempt marks through all vertices of a tree path. Ignoring reclosures and even omitting the final mark only increases the bound. The expected number of ordered tuples of $h$ marks before time $t$ is $t^h/h!$ per path, by integration over the ordered simplex. Union bounding,
$$
 \Pr(\text{front reaches distance } h\text{ by }t)
 \le L^2(et/h)^h\le L^2\,2^{-h},\qquad t\le h/(2e).
$$
On the complementary event all data errors are confined to the fixed disk of edges incident to vertices at distance less than $h$. That disk supports no primal or dual winding cycle. Any Pauli there either changes syndrome or is a stabilizer up to phase, since contractible loops are boundaries. The same applies to products of two errors there, giving the erasure correction condition for the entire disk. One fixed recovery at readout, discarding flags, suffices. Even for entangled inputs the recovered trace-norm error is at most twice the displayed probability.

Thus a linear time is achievable at any fixed positive temperature with vanishing error and a shallow equilibrium mixture. The activation constraint is essential to this example. The result separates the literal existential test from temperature-dependent topological-order questions with stronger noise quantifiers, such as those motivated by the [fermionic toric code](https://arxiv.org/abs/2503.02928).

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
