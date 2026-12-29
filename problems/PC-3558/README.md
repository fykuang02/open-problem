# Explicit anisotropic product bounds for square-lattice FK percolation below one

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-3558](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3558). Fix $0<q<1$ and bond probabilities $p_a,p_b\in(0,1)$ in the two coordinate directions. Put
$$
 x_i=\frac{p_i}{p_i+q(1-p_i)},\qquad
 D(x)=1-(1-q)x_a^2x_b^2,\qquad
 L(p)=1-(1-q)(1-p_a)^2(1-p_b)^2.
$$
Write $\Pi(u)$ for the independent product law with directional open probabilities $u_a,u_b$. Every local limit $\phi$ of finite boxes, even with arbitrary partitions wiring the boundary vertices, satisfies the following stochastic comparisons.
$$
 \begin{aligned}
 \phi&\preceq\Pi\big(1-c_i(1-x_i)\big)
 &&(c_a,c_b\ge1,\quad c_a^2 c_b^2 D(x)\le1),\\
 \Pi(b_i p_i)&\preceq\phi
 &&(b_a,b_b\ge1,\quad b_a^2 b_b^2 L(p)\le1).
 \end{aligned} \tag{1}
$$
These two families can be used separately. The budgets are exact for the respective one-plaquette and one-star comparisons uniformly in exterior wiring, within the specified direction of improvement.

### Consequences for (i) and (ii)

Define
$$
 F(u,v;\rho)=u+v+(\rho^{-1/2}-1)\max(u,v).
$$
* If $F(1-x_a,1-x_b;D(x))>1$, all connection probabilities to distance $r$ are bounded by $C e^{-c r}$, uniformly in the vertex and limit law.
* If $F(p_a,p_b;L(p))>1$, there is an infinite occupied cluster almost surely in every limit.

Indeed allocate the entire gain to the larger coefficient, giving it multiplier $\rho^{-1/2}$ and the other multiplier one. This maximizes the sum under the given product budget, since at product equality the objective is convex as a function of the log multiplier. Use the independent square-lattice critical line $u_a+u_b=1$, exponential decay below it and almost sure percolation above it, as in [Grimmett and Manolescu, `1, pp. 3–6](https://arxiv.org/pdf/1108.2784). Above the line positive percolation probability for the product law implies almost sure existence by ergodicity of that law. Stochastic domination transfers this increasing event without assuming ergodicity of $\phi$.

These criteria strictly extend the elementary comparisons $x_a+x_b<1$ and $p_a+p_b>1$, across every interior point of those two lines. For instance at $q=1/2$ one obtains exponential decay for $(p_a,p_b)=(3/7,403/1597)$ and percolation for $(2/5,597/1000)$. The former has $x_a+x_b=1.003$ and the latter $p_a+p_b=0.997$. [Beffara, Faipeur and Oke, Theorems 1.2 and 1.4](https://arxiv.org/pdf/2512.16486) already give enhanced comparisons and extensions in the homogeneous setting via modified dynamics. The contribution here is an explicit two-parameter region from a finite block argument, including directional product budgets.

## 1. Upper bound on a cycle with arbitrary identifications

Consider a simple cycle with potentially different bond probabilities $p_e$ and any partition identifying its vertices. Permit lengths two (parallel edges) and one (a loop). Put $x_e=p_e/(p_e+q(1-p_e))$. For $c_e\ge1$ assume
$$
 \prod_e c_e\le\frac1{1-(1-q)\prod_e x_e}.
 \tag{2}
$$
Then the cycle law is dominated by independent variables with opening probabilities $1-c_e(1-x_e)$. These belong to $(0,1)$ since $1-(1-q)\prod x_e>1-x_e$ for each $e$.

First assume no identifications. In a configuration with occupied set $A$ the component count is the vertex count minus $|A|$ plus one if all edges are occupied. Thus relative to independent openings $x_e$ the law multiplies the full configuration alone by $q$ and renormalizes by $D=1-(1-q)\prod x_e$. For any proper decreasing event $E$ the full configuration is excluded, giving probability $\Pi(x)(E)/D$. Under the proposed upper product law the likelihood relative to $\Pi(x)$ is at most $\prod c_e$ pointwise. This follows from the ratio $c_e$ on each closed edge and a ratio at most one on each open edge. Hence the proposed law assigns at most the FK probability to every decreasing event, as required. The all-closed event forces (2) under the free exterior.

If two distinct vertices are identified, split the cycle there into two shorter cycles. For each part, conditional on the full configuration of the other, its law is again FK on that shorter cycle with a partition of its vertices. This follows by contracting the exterior occupied edges, since components disjoint from the part contribute a constant to the conditional weight. Each shorter cycle satisfies (2) with its restricted multipliers. Indeed their product decreases on taking a subset and the product of $x_e$ increases. Induction on length applies to either part conditionally, and hence also to its marginal. For an increasing function replace the first part by its independent upper law conditionally, then integrate the resulting increasing function of the second part against its upper law. The induction starts with a loop, covered by the free calculation. This proves the assertion even for crossing identifications.

## 2. Lower bound on an interior star

Condition on all other bonds about a full four-edge star, with its center an interior vertex. In the remaining graph the center is isolated. Partition the neighbors according to exterior connectivity. Edges to a common exterior component form a bundle. Each nonempty bundle merges that component with the center, decreasing the component count by exactly one. Consequently the conditional law factors into independent bundles. In each bundle $B$ start with independent $p_e$, multiply the probability weight of the empty configuration alone by $q$, then renormalize by
$$
 L_B=1-(1-q)\prod_{e\in B}(1-p_e).
$$
For multipliers $b_e\ge1$ satisfying $\prod_{e\in\mathrm{star}} b_e\le 1/L(p)$ we have $\prod_{e\in B} b_e\le 1/L_B$. All $b_ep_e<1$ since $L(p)>p_e$. A proper increasing event in the bundle excludes the empty configuration. Its FK probability is the original product probability divided by $L_B$. Under independent probabilities $b_e p_e$ the likelihood ratio relative to the original product law is at most $\prod_{e\in B} b_e$. This proves the lower comparison for each bundle and thus the entire star. When all four neighbors are identified the all-open event forces the budget in (1).

## 3. Passing to arbitrary limits

The black plaquettes of a checkerboard partition the bonds of the full lattice. For any finite set of test bonds, take the finitely many containing black plaquettes. In sufficiently large boxes each is complete and interior. Conditional on all other bonds its law has precisely the vertex identifications in the first argument. Replacing these blocks successively under any bounded increasing test function gives the upper law of (1). More explicitly, after integrating out a block against the independent comparator, the remaining function is increasing on the other bonds and the expectation is under their original marginal. The next conditional comparison persists under marginalization by averaging over omitted bonds. For the lower comparison use the analogous partition into stars centered on the even sublattice. Each edge belongs to exactly one such star. Pass the cylinder inequalities to the local limit. They give stochastic order on the countable product, for example by taking a weak subsequential limit of finite ordered couplings on increasing boxes.

The proof uses no positive association of FK measures and no ordering of the limit laws in the parameters. The region between the certificates is still substantial. In particular this does not identify the transition, prove uniqueness along the [self-dual curve](https://arxiv.org/abs/2306.01527), or show continuity of the percolation density in (iii).

## Reproducible checks

Run `python -I -B check.py`. For the two examples, using multipliers $(1,101/100)$, the [code](check.py) enumerates all 15 exterior partitions, all 16 bond configurations and all 168 increasing events of each block. The [exact rational checks](check_output.txt) give upper probabilities $(3/5,39703/100000)$ and lower probabilities $(2/5,60297/100000)$.
