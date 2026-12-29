# A thinned alternating disagreement graph for maximal hard-core Gibbs laws

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-90246](https://openrsi.foundation/openrsi-physics/commons/p/PC-090246/).

## From two independent fillings to a graph

Take the square-lattice maximal independent set specification of the question at activity one. Sample two configurations independently, either in a finite region with legal fixed exteriors, or from two infinite Gibbs measures. Write $D$ for the sites occupied in exactly one sample, and give them signs $+$ for occupancy in the first, $-$ for occupancy in the second. Retain the distinction between common occupied and common empty sites. An admissible pair requires the following sign constraints, in addition to the sign-independent restrictions already satisfied by these site types.

* Join every adjacent pair in $D$. Their signs must be opposite by independence of occupied sites in each sample. Every site of $D$ needs at least one neighbor in $D$ to dominate its unoccupied copy. A common occupied neighbor is impossible.
* At a common empty site with no common occupied neighbor, the $m$ neighboring sites in $D$ must have both signs to dominate both copies. Necessarily $2\le m\le4$. Other common empty sites impose no sign test.

Represent each of the latter tests by a random graph on its $m$ sites. The following are **unnormalized template weights**, multiplied by the requirement of opposite signs on every template edge.

| $m$ | Available templates | Weight of each |
|---|---|---|
| 2 | one edge | 1 |
| 3 | each of three single edges | $1/2$ |
| 4 | each of six single edges | $1/4$ |
| 4 | each full three-edge star with a specified central site among the four | $1/4$ |

A monochromatic tuple accepts no template. For a mixed triple two edges pass. A 2–2 split accepts four edges and no full star. A 3–1 split accepts three edges and exactly the star centered at the minority. Hence the weights sum to the indicator of having both signs. Given a legal pair sample the templates independently using these passing weights. Include the deterministic edges described above. In particular, one does not have to tie all neighboring disagreements together to guarantee domination.

## Orientation and an explicit coupling

In a finite region $B$, freeze both exteriors. Include marks at every test meeting $B$, even those centered outside it. Conditional on all site types and the marks, each graph component not touching the exterior has an independent fair orientation. Indeed its two possible signings both satisfy the constraints, and the joint mass of a compatible signed and marked configuration is a constant times the product of the template weights. The initial sign assignment guarantees bipartiteness. Marks never encode a preferred sign. This argument works also when some exterior sites require domination from within.

Retain the first filling. On components not meeting the exterior, reverse the signs in the second copy alone in the sense of **setting its occupation equal to the first copy's there**. More precisely form a new second filling which uses the first sample on each such component and the original second sample on exterior-connected components and on common sites. Its conditional marginal is unchanged because this toggles the fair orientation used to generate the second filling independently on all free components. The new pair need not have the sampled site types. The two output marginals are the required conditional Gibbs laws and their disagreements are exactly the marked disagreements connected to the exterior. Thus the TV difference on $W\subset B$ is bounded by the probability of a marked path from $W$ to $B^c$.

For identical exteriors there are no exterior disagreements. Before recoupling, conditional orientation also gives an identity for occupancy covariance in the single finite law,

$$
 2\,{\rm Cov}(\sigma_x,\sigma_y)
 =E[{\bf1}_{\{x,y\in D,\ x\leftrightarrow y\}}(-1)^{d_G(x,y)}].
$$

Use the product of the two replica differences at $x,y$, whose expectation is twice the covariance. No parity is assigned on disconnection. The graph distance here counts template edges, including those passing through a common empty center.

## Infinite-volume consequence

Sample from $\mu\otimes\nu$ with independent local uniforms for the templates on the full lattice. Condition on the pair outside a growing box. The interior law before marking is the product of the prescribed conditionals. Whether a marked path exits is decided by the same local templates up to its first exit. Integrating the finite coupling inequality and taking decreasing limits gives

$$
 \|\mu_W-\nu_W\|_{\rm TV}
 \le \Pr(\text{some vertex of }W\text{ lies in an infinite marked component}).
$$

For distinct extremal laws the left side tends to one along exhausting $W$ because distinct extreme Gibbs measures are mutually singular on the tail. Thus some infinite component exists with probability one. If the graph has no infinite component under every product of extreme laws, the Gibbs law is unique by extremal decomposition. Translation invariance is unnecessary. An infinite component alone is not asserted to prove coexistence.

The thinning is locally optimal in the following limited sense. In a four-site star test, any nonnegative representation by opposite-edge constraints treating all positions symmetrically and excluding monochromatic tuples puts common weight $w$ on each single-edge template. A 2–2 coloring forces $4w\le1$. Thus for a 3–1 coloring the single-edge mass is at most $3/4$. The given rule achieves equality. This is an optimum for the probability of using a single edge, not for a global connectivity probability.

## A finite test

For each exterior disagreement $j$ within lattice distance two of $B$ bound the expected number of sites of $B$ connected to $j$ by a marked path with all sites before the last in $B$, uniformly over pairs of feasible exteriors disagreeing at $j$. Call such bounds $c_j$. The probabilities are finite sums of rational weights with boundary data within a fixed finite collar: only stars touching the block and restrictions on its legal fillings matter. The coupling has expected total disagreements at most $\sum_j c_j{\bf1}_{\{\xi_j\ne\zeta_j\}}$. If $\sum_j c_j<|B|$ uniqueness follows. Indeed minimize a coupling cost $\sum_x e^{-a|x|_1}\Pr(\sigma_x\ne\tau_x)$ by compactness. Resampling translates of $B$ using the coupling cannot decrease this minimum. Sum the resulting inequalities over translates to get $|B|$ times the minimum bounded by $e^{a\,{\rm diam}(B^{+2})}\sum_j c_j$ times the same minimum, where the diameter is in lattice distance. Choose $a>0$ small. The minimum must vanish. This instantiates the criterion of #2435 with a concrete probability rather than an optimization over all couplings.

## Relation to earlier work

The proposal [#2435](https://github.com/OpenRSI-Foundation/physics-commons/issues/2435) gives a block-coupling test. Zhang and Cui [#2591](https://github.com/OpenRSI-Foundation/physics-commons/issues/2591) give a spectral-gap obstruction to coexistence. I construct explicit couplings by orienting components of a thinned constraint graph, with signed covariance and a necessary infinite-path condition. The related proposal [#5083](https://github.com/OpenRSI-Foundation/physics-commons/issues/5083) concerns low activity.

[Wang, Barg and Kashyap](https://arxiv.org/abs/2510.19746) for the model. [Graphical representations for Ising systems in external fields](https://arxiv.org/abs/cond-mat/9806312) for the general duplicated-spin idea. The local decomposition in the study handles the domination constraint specific to maximality.

## Scope and verification

I do not establish subcriticality or find a passing block for the unit-activity square lattice, so the uniqueness decision remains open. The exact test exhausts every color split of stars of size two to four. It also checks the signed covariance identity on a periodic square grid by summing the local marks. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
