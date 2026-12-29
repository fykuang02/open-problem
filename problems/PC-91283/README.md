# A size versus hopping-norm obstruction for inner Hubbard lifts

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-91283](https://openrsi.foundation/openrsi-physics/commons/p/PC-091283/) · Partial result

## A restricted negative answer

Use the spin-summed edge gain $h_{ij}(P)=2\sum_\sigma\operatorname{Re}\gamma_{i\sigma,j\sigma}$, so the kinetic term has the opposite sign. Let the lift be a nonempty affine slice of real positive semidefinite $r\times r$ matrices $X$ of trace one, mapped to physical 2-RDMs $P(X)$ as in the question. Suppose for all $i<j$ there are real symmetric matrices satisfying

$$
 h_{ij}(P(X))=\operatorname{tr}(A_{ij}X),\qquad \|A_{ij}\|\le B
$$

on the slice. No bound on the lifted interaction is required. Define $\alpha=0.45(\sqrt{40}-6)$ and $a=\alpha K-3K/(K-1)$. For $a>0$, achieving the requested ratio forces

$$
 B^2\log r\ \ge\ \frac{a^2}{1152 K}.
$$

In particular if **all** trace-one PSD inputs give physical 2-RDMs and there are no further constraints, each edge representative automatically has norm at most 2. Indeed each spin contributes an operator of norm one and all rank-one real projectors are feasible. Thus even arbitrary linear images of this entire base, including real trial-subspace compressions, need exponential size. More generally polynomial size forces $B=\Omega(\sqrt{K/\log K})$ on trace-one slices. The physical bound only holds on the feasible set. It cannot simply be used on directions outside a general slice.

## Proof

Fix a cycle on $K$ vertices plus its antipodal matching, including $K=4$. Test every relabeling. On each matching pair put a two-electron Hubbard dimer ground state. The singlet and symmetric double-occupancy states give the matrix with rows $(0,-2),(-2,12)$ after a phase choice. Its smaller eigenvalue is $6-\sqrt{40}$. Fixed pair charges kill all cross-pair hopping expectations. The trial energy is $(6-\sqrt{40})K/2$. Since double occupancy is nonnegative, every successful relabeling must have a feasible witness with total edge gain at least $\alpha K$.

Write $M_\pi=\sum_{\{i,j\}\in E} A_{\pi(i)\pi(j)}$ for a uniform permutation and use symmetric edge labels. For every feasible $X$,

$$
 \operatorname{tr}((\mathbb E M_\pi) X)
 =\frac3{K-1}\sum_{i<j}h_{ij}(P(X))\le\frac{3K}{K-1}.
$$

Indeed the edge sum over the complete graph equals $K$ times the expected occupation of the constant spatial orbital (including both spins) minus the total particle count $K$. Consequently $\lambda_{\max}(M_\pi-\mathbb E M_\pi)\ge a$ on every successful permutation, even when the witnesses depend on it.

Expose the images of the vertices in order and use the Doob martingale for $M_\pi$. Given a prefix, completions at two possible next images are coupled by transposing those images. At most six edges are replaced, giving norm change at most $12B$. The same bound holds on each difference from the conditional mean by convexity. Matrix Azuma with $K$ squared-difference bounds $(12B)^2 I$ gives probability at most $r\exp(-a^2/(1152 K B^2))$. This proves the claim, and bounds the fraction of successful relabelings even if the target is relaxed to average-case success. The case $B=0$ fails directly.

## A stronger bound for a finite menu of states

Suppose the set is a polytope. For each vertex, its physical one-body matrix obeys $0\le\gamma\le I$, $\operatorname{tr}\gamma=K$. At any site $i$,

$$
 \sum_{j\ne i}|h_{ij}|^2
 \le 8\sum_{\sigma,j}|\gamma_{i\sigma,j\sigma}|^2\le16.
$$

Thus the graph of edges with $h_{ij}\ge\alpha/3$ has maximum degree at most $D=144/\alpha^2$. The remaining edges of the tested cubic graph contribute at most $\alpha K/2$ and each large edge contributes at most 2. At least $\alpha K/4$ edges must be large. A greedy matching among them has size at least $\alpha K/20$ since selecting one edge eliminates at most five. For $m=\lfloor\alpha K/20\rfloor$, there are at most $2^{3K/2}$ possible preimage matchings. The probability that a fixed matching maps entirely into the large-edge graph is bounded by $(D/(K-2m+1))^m$ by exposing endpoints pair by pair. A linear objective attains its optimum at a vertex. Covering all permutations therefore needs at least

$$
 2^{-3K/2}\left((K-2m+1)/D\right)^m
 =\exp(\Omega(K\log K))
$$

vertices asymptotically. This is a vertex bound only, with no implication of that size for arbitrary extended formulations.

## Relation to earlier work

I use the model and ratio proposed in [#11285](https://github.com/OpenRSI-Foundation/physics-commons/issues/11285). The proof uses only permutations of a single cubic graph at each size.

The concentration step uses [Tropp, User-friendly tail bounds for sums of random matrices](https://arxiv.org/abs/1004.4389), matrix Azuma. For context see [Lee, Raghavendra and Steurer](https://arxiv.org/abs/1411.6317) on unrestricted semidefinite lower bounds. Their combinatorial lower bounds are not applied to Hubbard energies here.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 with NumPy. The saved output is [here](check_output.txt). The check diagonalizes the two-particle dimer and enumerates relabelings of the eight-vertex graph to test the mean and bounded-difference estimates.
