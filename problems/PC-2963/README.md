# PC-2963 · Periodic Gibbs states from a parity lift of finite spin systems

**Two special cases.** Both assertions of [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002963/) hold for the full one-dimensional class and for the signed, multi-component spin systems below in every dimension. In the second family a finite graph determines how odd translations permute the phases, including when several components order independently. Neither result classifies unrestricted higher-dimensional interactions.

The general questions appear in [Peled and Spinka, Sec. 11.4](https://arxiv.org/pdf/2010.03177#page=89). The line argument is elementary transfer theory. The higher-dimensional deduction uses [Raoufi, Theorem 1](https://arxiv.org/pdf/1710.07608#page=3) on a transitive ferromagnetic Ising graph, then removes the symmetry averaging and treats possible dependence between disconnected components.

## 1. The line, allowing arbitrary forbidden pairs

Set $T_{ij}=\sqrt{a_i}w_{ij}\sqrt{a_j}$. Each legal configuration uses one connected component of the support graph. Discard isolated vertices without loops. On a remaining component let $r$ be the Perron root and $v$ a positive unit Perron vector. Put
$$
 P_{ij}=T_{ij}v_j/(rv_i),\qquad \pi_i=v_i^2.
$$
The period $k$ is one or two by symmetry. In period two the part occupied at even sites is fixed by the exterior of any interval. On each such orientation the only Gibbs state is the two-sided Markov chain with transition $P$ and marginal $k\pi_i$ on the applicable class. Indeed the Gibbs conditional law on an interval is the $P$-bridge by telescoping. Given distant endpoints $i,j$, the probability of the central string $s_0,\ldots,s_b$ is
$$
 \frac{(P^m)_{i s_0}\big(\prod_{a=0}^{b-1}P_{s_a s_{a+1}}\big)
 (P^m)_{s_b j}}{(P^{2m+b})_{ij}}.
$$
Along admissible classes the long powers converge uniformly to $k\pi$ at their target, by primitivity of the blocks of $P^k$. This gives the stated law and also mixing under shifts by $k$. Component and orientation are tail events, so arbitrary Gibbs states are mixtures of these laws.

For each law the entropy rate plus mean log weight is $\log r$, using $\log P_{ij}=\log T_{ij}+\log v_j-\log v_i-\log r$ and periodic averaging. A finite mixture contributes at most the entropy of its mixing label to any block entropy beyond the weighted average. The free partition function on $n$ sites is $(\sqrt a)^\top T^{n-1}\sqrt a$, with growth rate given by the largest component root. Thus every maximizing component contributes exactly one fully translation-ergodic law, obtained by uniformly averaging its orientations. All their mixtures, even with unequal orientation weights, are invariant under even shifts.

## 2. An all-dimensional class

Take finitely many groups $i$ with multiplicities $r_i\ge1$. A visible site spin is a vector $m$ with $m_i\in\{-r_i,-r_i+2,\ldots,r_i\}$. For symmetric real matrices $U,J$ use
$$
 a_m=\exp(m^\top U m/2)\prod_i {r_i\choose (r_i+m_i)/2},
 \qquad w_{m n}=\exp(m^\top J n).
$$
Use the following finite hypotheses.

* Expand group $i$ to $r_i$ sign layers, one per copy. On distinct layers of the same cell the coupling is $U_{ij}$ and across nearest cells it is $J_{ij}$, including equal layers across cells. Every layer has a nonzero intercell neighbor.
* There are signs $s_{b,i}$ for parity $b=0,1$ such that multiplying the spin in group $i$ of parity $b$ by $s_{b,i}$ changes all couplings to their absolute values. Ignore self-constants within a cell.
* On the finite set of layers join indices linked by either nonzero coupling. Within each connected part the permutations preserving **both** absolute coupling tables act transitively. These permutations need only be symmetries of the expanded model.

Build a finite graph on (parity, layer) pairs, joining nonzero onsite couplings at equal parity and nonzero intercell couplings at opposite parity. Let $k$ be its component count. Every periodic Gibbs state is a mixture of at most $2^k$ product phases after lifting and changing signs. Every phase is invariant under even translations in the original coordinates. More precisely, retain one sign choice per component if its Ising plus and minus states coincide, otherwise retain both. Fully translation-ergodic states are the uniform orbits of these choices under an odd shift.

## 3. Proof of the lift and classification

Replace $m_i$ by the sum of $r_i$ signs. Conditional on visible spins assign the sign vectors independently and uniformly on each fibre. This gives an affine bijection of Gibbs states with the expanded Ising system. Indeed in any finite set of whole cells the fibre counts cancel the binomial factors, and the remaining weight is exactly the expanded interaction up to constants. Conversely expanded conditional weights are uniform on fibres, even given the exterior. Whole-cell specifications imply those on partial cells by conditioning again. Apply the parity signs in the hypotheses. A periodic state stays periodic after restriction of its period group to even shifts.

The positive-coupling graph on all cells has precisely the components of the finite parity graph lifted to the lattice. A layer at $x$ reaches the same layer at $x+e+e'$ through any of its intercell neighbors, for arbitrary signed unit steps $e,e'$, by symmetry of $J$. Such pairs generate the even translations. Every finite parity path can be lifted starting at any representative. This proves the claim.

Each lifted component is an infinite locally finite amenable graph. The cells in growing cubes give a boundary of order side length to power $d-1$ and volume of order side length to power $d$. It is transitive under the component stabilizer in translations times the finite layer symmetry group. In fact the group on the enclosing layer part maps any vertex to any other, and if they lie in one component that map stabilizes the component. The absolute couplings are invariant, ferromagnetic, irreducible on the component and locally summable, as required by Raoufi.

A periodic Gibbs marginal on a component has finite orbit under this stabilizer, since a finite-index subgroup of the translations preserves it. Its uniform orbit average is an invariant Gibbs state and hence a mixture of the plus and minus states by the cited theorem. These are extremal in the full Gibbs simplex. For example, every Gibbs law is stochastically dominated by the plus state by ferromagnetic comparison, so any convex decomposition of plus must have equality on every increasing cylinder event in every term. The same holds for minus. By uniqueness of extremal Gibbs decomposition, each orbit member already has only those extremal components.

For clarity, arbitrary correlations of spins between different components cannot survive after fixing their phase labels. In a joint Gibbs state the conditional law of one component given all the others is Gibbs there, by the product specification. Its marginal has only the two possible extremal labels. They are distinguished when different by a tail event, for instance the limiting magnetization along even translates of a layer with distinct means. The limits exist and are constant because tail triviality gives mixing for local observations under distant even translations. Such a layer exists by stochastic ordering. Condition the joint state on the finite tuple of these tail labels. The result is still Gibbs and each marginal remains its designated extremal state, since further conditioning decomposes that state into Gibbs marginals. Now the conditional law given all other components equals this extremal marginal almost surely. This proves product structure for each label tuple.

Even shifts preserve each component, its plus and minus states, and the sign gauge. An odd shift interchanges the parity copies and multiplies signs in the transformed variables by $s_{0,i}s_{1,i}$. This multiplier is constant on each connected component because the two shifted gauges have the same transformed couplings. The action is an involution on the label tuples. Each product phase is mixing for even shifts by tail triviality on finitely many components. Thus a uniform orbit is translation ergodic, and invariance forces any invariant mixture to have constant weights on each orbit. The affine lift preserves these conclusions. All visible weights here are strictly positive, so periodic Gibbs states have maximal pressure. Directly, finite-volume conditionals differ from the free law by a log density bounded by a boundary-order constant. The same bound holds for their mixture, and dividing its relative entropy by volume gives the pressure equality.

## 4. A nine-state example

Take $r_1=r_2=2$, with onsite ferromagnetic interaction of strength $\log 3$ between the two copies of each group and bond weight $2^{-m_1 n_2-m_2 n_1}$. This corresponds to diagonal $U=(\log 3)I$ up to a common activity factor. Negate all odd-cell signs. The graph has two components, distinguished by group label plus parity modulo two. If both order, an odd shift acts by $(u,v)\mapsto(-v,-u)$ on the phase signs. There are three ergodic translation-invariant states in this case. This count is conditional on ordering and does not locate the transition.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with the standard library. It checks a tied reducible transfer problem, enumerates all 81 visible two-site weights in the example, and tests the component and phase-label actions on a finite torus.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
