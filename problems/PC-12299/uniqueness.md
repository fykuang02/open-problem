# Uniqueness before passing to the continuum

The comparison of characteristic functions alone would suffice to identify a common scaling limit for all infinite-volume subsequences. Here we establish uniqueness of the thermodynamic state for every sufficiently small mesh at a fixed nonzero magnetic strength. This prevents any ambiguity in the order of limits in the question.

We use [the transformed interaction](solution.md) at the stopping scale $d=ar\in[\delta/b,\delta]$. Its exponent relative to the zero-field critical nearest-neighbor model consists of the terms
$$
 h'a^{15/8} P_{r,z}\sigma_z\quad(z\in\mathbb Z^2),
 \qquad\text{and a real list } E,\qquad
 B_r(E)\le C d^{15/4}+o_{a\downarrow0;\delta}(1),                \tag{U1}
$$
where $h'\ne0$. The notation in (1) of [local.md](local.md) includes the exponential weight. All limits below first fix the physical comparison boxes, then take $\delta$ sufficiently small, then $a$ sufficiently small depending on $\delta$. We may assume $h'>0$ by reversing spins. No sign constraint is made on $E$.

## 1. Uniform comparisons in the pure model

Here are the likelihood-ratio estimates we use. We include the derivation following [OpenAI, Buffered comparison and stopping-band resolution in critical Ising, Section 2](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Buffered-comparison-and-stopping-band-resolution-in-critical-Ising-September-23-2026/paper.pdf). In a finite ferromagnetic Ising graph with arbitrary real fields, allow common prescribed spins. Delete these vertices, retaining their induced fields. Prescribe two different configurations on a set $J$, and consider the law on another, disjoint set $I$. In the graph with common pins deleted, contract $I,J$ separately to terminals and set all fields to zero. Let $q_0$ be the zero-field terminal correlation, equivalently the FK connection probability. For every configuration on $I$ the absolute log ratio of its probabilities is at most
$$
 4\operatorname{arctanh}q_0.                                     \tag{U2}
$$

In fact, let $f(x,y)$ be the log joint marginal at terminal configurations before contraction. This function has nonnegative mixed differences. For two individual spins conditional on any other prescribed spins this follows by ferromagnetic association in the remaining graph, since nonnegative covariance for two binary spins is the sign of the two-by-two determinant. Sum individual mixed differences to get the ordered rectangle inequality $\Delta(u,v;s,t)=f(u,s)+f(v,t)-f(u,t)-f(v,s)\ge0$ for $u\le v,s\le t$. For arbitrary $x,x',y,y'$ the rectangle $D=f(x,y)+f(x',y')-f(x,y')-f(x',y)$ has absolute value at most $F=\Delta(-,+;-,+)$ with constant extreme configurations. Indeed
$$
 F-D=\Delta(-,x';-,y)+\Delta(x,+;y',+)
       +\Delta(x',+;-,y')+\Delta(-,x;y,+).
$$
Exchange $y,y'$ for the other sign. Restricting the spins on each terminal set to be equal implements contraction. The resulting two-spin marginal has coupling $F/4$. Modify only the two terminal fields to cancel its one-spin terms. Then the covariance equals $\tanh(F/4)$, bounded by $q_0$ by [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2). The oscillation in $x$ of the conditional log ratio is bounded by $F$ and the ratio has mean one under the denominator law. This proves (U2), which also allows mixtures on either side.

On the critical square lattice, when one terminal set lies in a square of radius $w$ and the other outside a concentric square of radius $R>w$, the bound is a constant for any fixed ratio $R/w>1$ with macroscopic lattice widths. For $R/w\ge 8$ it is at most $C(w/R)^\alpha$ for some $\alpha>0$. To see this, restore any deleted edges and vertices or missing parts of the annulus before bounding the zero-field connection from above by ferromagnetic monotonicity. A dual closed-edge barrier has probability bounded below across any annulus of fixed nondegenerate ratio by the [critical FK-Ising rectangle theorem of Duminil-Copin, Hongler and Nolin](https://arxiv.org/pdf/0912.4253) and FKG applied to finitely many overlapping rectangles. This holds uniformly under exterior wiring, hence the probability of avoiding all such barriers decays geometrically in the number of disjoint dyadic collars. This argument bounds $q_0$ away from one for fixed ratios and by a power for large ratios. The bound on TV follows by exponentiation. In particular it applies with common pins right next to either set.

## 2. A block coupling in the pure model

Tile the lattice by square cells of $s=\lfloor S/a\rfloor$ sites per side, with physical size approaching $S$. Consider a block of $n\times n$ cells with arbitrary exterior spins, and the pure model with site field $h'a^{15/8}$. The **interior cells** are all cells except the outermost ring of the block. The entire interior has TV distance at most
$$
 C n^2 e^{-cS}                                                   \tag{U3}
$$
between any two boundary prescriptions, for large $S$ and small $a$. Constants may depend on $h'$.

All the following radii are physical max-norm radii. For each interior cell use a square annulus with radii $0.6S$ and $1.2S$ centered at the nearest lattice site to its center. It surrounds that cell and leaves a buffer of fixed relative width to the block exterior. In a block with free boundary, [Camia, Jiang and Newman, Definition 2 and Proposition 2, (16)](https://arxiv.org/pdf/1707.02668v4#page=11) imply that except with probability $e^{-cS}$ a nearest-neighbor circuit of plus spins surrounds the inner square inside the annulus. Indeed their estimate is for vertices connected to the plus ghost in the FK representation. One may start with a free annulus and use stochastic domination after adding the other bonds of the free block, with the same ghost. The event of such a circuit connected through annular edges and ghost edges is increasing. The spin statement follows by the FK spin coupling. We use the FK estimate for the free comparison, without interpreting a minus spin boundary as free FK wiring.

Compare the free spin law with any prescribed exterior law through a common intermediate square contour of radius, for example, $1.35S$. Conditional on its spins the inside kernels coincide. The two mixtures give a probability of failure at most $C e^{-cS}$ by (U2) for the annular target. All radii can be rounded by a bounded number of lattice steps.

To couple two prescribed exteriors, include an all-minus exterior as a common lower law. Explore from the outside, testing first the boundary sites and continuing inwards only through minus sites of the lower configuration. At each chosen site use a common uniform random variable to sample the conditional spin in each law. Ferromagnetic order keeps both configurations above the lower one by conditioning on the revealed spins. This adaptive exploration preserves all marginals since, given the current histories, the respective remaining conditional laws can be coupled recursively with the prescribed next-site marginals. A tested lower plus site is common plus. When exploration stops, every unrevealed component has a common plus boundary and can be sampled identically. A surrounding lower plus circuit prevents exploration from entering the cell it encloses, by planarity. The union bound over interior cells proves (U3).

Now suppose the two exteriors differ on just **one** exterior cell adjacent to the block, allowing diagonal adjacency. First maximally couple the interior as a whole, at failure cost at most $n^2$ cell disagreements. On agreement pin those spins in common. In the remaining outer ring, maximally couple all cells at cell distance greater than $m$ from the changed exterior cell, jointly. Common pins including the entire interior are allowed in (U2). The prescribed difference lies in a square of radius $s$ and the distant target is at distance at least $(m-1)s$ from its center. Thus this second failure has conditional probability at most $C m^{-\alpha}$ for $m\ge10$. The ring has at most $4n$ cells and at most $C m$ cells near the change. Fill all remaining spins according to their conditional laws. The expected number of differing cells is bounded by
$$
 c_{\rm pure}\le C n^4 e^{-cS}+C n m^{-\alpha}+C m .             \tag{U4}
$$
The constants of the last two terms do not grow with $S$ or $n$.

## 3. Passing to the transformed law and proving contraction

By (U1) and [the whole-square bound (N2)](nearest.md), on this same block the transformed conditional distribution is within
$$
 \epsilon\le C_{n,S}d^{7/8}+o_{a\downarrow0;\delta,n,S}(1)
$$
in total variation of the pure law with the same exterior. In (N1)–(N2) take a constant sequence in the auxiliary volume parameter. The proof there applies to $ns$ as well as $\lfloor nS/a\rfloor$ since both side lengths tend to the same fixed physical size. Couple each transformed law maximally to its respective pure law and glue these couplings to (U4) by conditioning on the two pure samples. This costs at most $2n^2\epsilon$ extra disagreements. We never require a small total variation error after pinning an interior of small probability in the transformed model.

For an exterior cell at cell distance $p\ge2$ from the block, the averaged magnetic terms cannot connect it to the block once $2r<s$. Every error carrier meeting both has diameter at least $(p-1)s$. From (1), (3) and (U1), the sum of its possible sup norms over such carriers is bounded by
$$
 C(1+ns/r)^2 B_r(E)\, e^{-c(p-1)s/r}.
$$
Indeed cover the block by radius-$r$ squares and use the exponential weight for the diameter. A change in the exterior changes a log weight by at most twice this sum. A maximal coupling thus costs at most
$$
 c_p=C n^2 (1+ns/r)^2 e^{-c(p-1)s/r}                            \tag{U5}
$$
cell disagreements, enlarging constants by using $\min(1,e^u-1)\le C u$ for $u\ge0$ and taking $B_r(E)\le 1$. Put $c_1$ equal to the right hand side of (U4) plus $2n^2\epsilon$. For arbitrary exteriors the transport cost in cell Hamming distance is at most the sum of $c_p$ over their differing cells. This follows by changing one cell at a time and applying the triangle inequality for the minimal expected distance. For infinite changes use uniform continuity of the finite-block kernels and summability of (U5).

Choose $m$ large, then $n$ large, then $S$ large so that the adjacent contribution $(4n+4)c_{\rm pure}$ is less than $n^2/4$. At fixed choices take $\delta$ sufficiently small, then $a$ sufficiently small. The same adjacent contribution with $c_1$ is less than $n^2/2$ and the distant sum is less than $n^2/4$, since $s/r$ is at least $S/(2\delta)$. Thus for some small $\kappa>0$
$$
 \sum_{p\ge1} (4n+8p-4)c_p e^{\kappa(n+p)}<n^2 .               \tag{U6}
$$
Here $4n+8p-4$ is the number of exterior cells at max-distance $p$ from the block. The exponential decay permits the slight increase from $\kappa=0$.

Finally, let two Gibbs measures of (U1) be coupled to minimize
$$
 D=\mathbb E\sum_{i\in\mathbb Z^2} w_i{\bf1}_{X_i\ne Y_i},
 \qquad w_i=e^{-\kappa |i|_\infty},
$$
where $X_i,Y_i$ are entire cell configurations. This minimum exists by compactness and continuity of the summable cost. Resample an arbitrary translated block $B$ according to an optimal unweighted block coupling given the exteriors. The marginals are unchanged by the Gibbs property. Optimal block couplings can be selected measurably, for instance by checking the finitely many basic feasible solutions of the finite transport problem in fixed order. Optimality gives
$$
 \sum_{i\in B}w_i\mathbb P(X_i\ne Y_i)
 \le (\max_{i\in B}w_i)\sum_{j\notin B} c_{\operatorname{dist}(j,B)}
                                \mathbb P(X_j\ne Y_j).
$$
Sum over all translated blocks. The left side is $n^2D$. At distance $p$ the maximal weight is at most $w_j e^{\kappa(n+p)}$. The right side is therefore bounded by the left side of (U6) times $D$. Hence $D=0$, proving uniqueness.

By (9) of [local.md](local.md) this implies uniqueness for the original spins. For fixed mesh only finitely many maps are taken. Small perturbations on any finite set of sites stay in the analytic balls by continuity, and their output differences have finite total norm at every step. The moment generating function of those spins is thus the same in all original Gibbs states. This determines all finite marginals. Existence follows by compactness for the original finite-range interaction, and every increasing-volume limit with the boundary receding, including a limit of periodic boxes, must have this unique law.
