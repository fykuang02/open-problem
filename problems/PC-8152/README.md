# PC-8152 · Edge WSK on cacti of maximum degree at least four with a cycle of length at least four

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008152/) · [Colorwise tensorization](https://arxiv.org/abs/2607.10119) · [Line-graph sampling](https://arxiv.org/abs/2609.27440) · [Local tree dynamics](https://arxiv.org/abs/2610.30625)

**Partial result.** The additional coverage relative to [Wang, Yoshida and Zhang, Theorems 1.8 and 1.12 and Corollary 1.10](https://arxiv.org/pdf/2607.10119#page=5) is simple cacti with **both** $\Delta\ge4$ and a cycle of length at least four. For $q\ge\Delta+2$, let $P$ be the global edge Wang–Swendsen–Kotecký (WSK) operator and $L$ the largest cycle length. Then
$$
 \operatorname{gap}(P)\ge \left(18 L^3 q^5 \binom q2\right)^{-1}.
$$
A cactus is a graph in which each edge belongs to at most one simple cycle. The proof applies to all simple cacti, with $L=1$ for forests. Both maximum degree and cycle length can grow. General biconnected graphs remain open here.

### Which cases were already known?

Proper edge colorings of $G$ are vertex colorings of its line graph $H$, whose vertices are the $m$ edges of $G$. For each color pair its connected components agree under this identification, so independent WSK swaps give the same transition matrix. The results of Wang, Yoshida and Zhang yield the faster $O(q^2(\log m+\log\log q))$ mixing bound in the following cases (for $m\ge2$). On connected cacti this is also $O(q^2(\log n+\log\log q))$ with $n$ original vertices.

* **Trees and forests.** Corollary 1.10 covers trees already at $q\ge\max(2,\Delta)$. Theorem 1.8 covers forests at the same threshold since their line graphs are chordal with clique number at most $\Delta$. In particular the $q=\Delta\ge2$ forest estimate in §1 below is only a byproduct of the reduction. Converting it to mixing by the elementary minimum-mass bound in §2 gives much worse size dependence.
* **Subcubic cacti.** For $\Delta\le3$ the line graph is outerplanar, so Theorem 1.12 applies at $q\ge3$, in particular in the stated regime. To see the embedding, first remove bridges in $G$. The remaining nontrivial pieces are vertex-disjoint cycles since two cycles sharing a vertex require degree at least four. In $H$ each cycle is a polygon. A bridge incident to it adds one vertex forming a triangle along the corresponding polygon side. These triangles can be placed externally, at most one per side. At off-cycle vertices, the incident bridges form cliques of size at most three. The pieces glue in a forest along single vertices representing bridges, which preserves outerplanarity by placing the next drawing in an exterior wedge at the shared vertex.
* **Cacti with only triangular cycles.** An induced cycle of length at least four in $H$ would give a simple cycle of the same length in $G$. Consecutive edges in its cyclic list share endpoints, and any repetitions of the meeting vertices would make nonconsecutive edges adjacent. Thus $H$ is chordal. Every clique comes from a star or a triangle, so Theorem 1.8 applies for $q\ge\max(3,\Delta)$ and hence for $q\ge\Delta+2$.

In the additional range a vertex of degree at least four gives a $K_4$ in $H$, precluding outerplanarity. A cycle of length at least four gives an induced cycle in $H$, precluding chordality. A square with two leaf edges at a single corner is a small connected witness. These two line-graph theorems therefore do not by themselves supply the bound in that range.

## 1. An orthogonal reduction

Order the blocks of the graph from a root block outwards in each block-cut tree, counting each bridge as one block. Isolated vertices can be ignored. A new block meets the earlier graph at most at a single vertex. Every component of the remaining graph attached to a connected prefix can touch it at just one vertex. Work with disjoint connected components in succession. In a cactus the blocks are edges or cycles.

The marginal of the uniform law on each prefix is uniform. Indeed the number of ways to extend at the next attached vertex depends only on the set of colors used there, and by color permutation only on its cardinality. Induction backwards over the remaining blocks proves the claim. Every proper prefix has an extension. A new bridge has at least one choice, and in a cycle every edge has at least four colors after excluding earlier incident colors, so sequential greedy coloring works. The same extension claim for general blocks holds whenever the graph has a coloring. A fixed extendible used set of the requisite cardinality can be sent to any other by a color permutation on the attached block.

For a fixed pair of colors the operator is an orthogonal projection in uniform $L^2$, averaging over independent exchanges on its components. The unlabelled edge set of the pair and its components are unchanged under these exchanges. On a prefix this projects exactly as if later edges were absent, because paths outside a connected prefix cannot join distinct components of the pair within it. Thus $P$ preserves the functions of each prefix. It is self-adjoint, so it preserves each successive orthogonal difference space as well.

It suffices to prove the gap in one such difference space. Write its function as $f(x,y)$ for the earlier coloring $x$ and the new block coloring $y$. For every $x$, $f(x,\cdot)$ has mean zero under the uniform allowed law on $y$. We may work with the WSK projection on this prefix. In particular **no probability of keeping all earlier colors fixed** will enter the bound.

Let the block have $\ell$ edges and abbreviate $C_q=\binom q2$. For an edge of this block and a chosen pair, the operator that averages the two possibilities only if that edge is a singleton component, and otherwise does nothing, is a projection whose range contains that of the full pair projection. A legal one-edge recoloring corresponds exactly to such a singleton with its old and new colors. Averaging the projection inequalities over the $\ell$ edges yields
$$
 \langle f,(I-P)f\rangle\ \ge\
 \frac1{4\ell C_q}\,\mathbb E_{x,y}
 \sum_{y'\sim_x y}(f(x,y')-f(x,y))^2. \tag{1}
$$
Here adjacency means a legal change at one edge. The factor $1/4$ is the variance for the two equiprobable values.

For a bridge there are $s\ge q-\Delta+1$ available colors. The expected sum on the right before the prefactor is $2s$ times the conditional variance, which proves the forest bound.

## 2. Uniform list-cycle estimate

Fix $x$. The edges of a new cycle in cyclic order are now sites $1,\ldots,\ell$ of a vertex-coloring problem with lists of size at least four. Only the two sites touching the attachment vertex can lose colors, at most $\Delta-2$ each. We prove a bound even for arbitrary such lists.

For each ordered pair of allowed strings $a,b$ construct a path from $a$ to $b$ in stages $j=1,\ldots,\ell$. Set site $j$ to $b_j$. First, if a neighbor uses $b_j$, recolor that neighbor to the least allowed color avoiding its two current neighbor colors and $b_j$. Process neighbors in increasing order. No finalized neighbor needs moving since the target is proper. Unchanged sites need no step. The path stays proper and has at most $3\ell$ steps.

Fix a directed step with pre-state $y$. The number of ordered input pairs using it, counted with occurrences, is at most $3\ell q^5 Z$, where $Z$ is the number of allowed strings. To see this, record the stage $j$ and the within-stage step index. Before the step, sites smaller than $j$ agree with $b$, and the suffix agrees with $a$ except possibly at $j,j+1,\ell$ (retain just valid suffix indices). Record the original $a$ colors on these at most three sites. Make the complementary word from $a$ on sites below $j$ and $b$ on sites at least $j$. Only the two cut edges can be improper. Recolor sites $j$ and $\ell$ greedily in succession to repair these cuts, even if they are adjacent, and record their at most two old colors. The repaired word is one of $Z$ strings. Undoing these repairs and using the recorded suffix exceptions and $y$ determines $a,b$ and the step occurrence. This includes triangles.

The double-sum expression for variance and Cauchy–Schwarz on each path now give
$$
 \operatorname{Var}_y f(x,y)
 \le\frac{9\ell^2 q^5}{2}\,\mathbb E_y
             \sum_{y'\sim_x y}(f(x,y')-f(x,y))^2 .
$$
By (1) this costs at most $18\ell^3 q^5 C_q$ times the WSK Dirichlet form after averaging over $x$. The orthogonal reduction takes the worst block constant without a sum over blocks. This proves the stated gap.

Finally $P$ is positive semidefinite as an average of projections. With $m$ edges, the usual uniform-law $L^2$ bound gives total variation at most $\tfrac12 q^{m/2}\exp(-t\operatorname{gap}(P))$ from every initial state. This is polynomial mixing at tolerance $1/4$.

[Check](check.py) · [Output](check_output.txt). The finite test exhausts paths and checks the encoding on small nonuniform lists. It also compares exact pair-update marginals on two triangles sharing a vertex.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
