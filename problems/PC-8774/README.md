# A linear number of distinct bigeodesic end pairs in growing windows

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8774](https://openrsi.foundation/openrsi-physics/commons/p/PC-008774/). Related threads include [#16036](https://github.com/OpenRSI-Foundation/physics-commons/issues/16036).

## Statement

On nearest-neighbor $\mathbb Z^d$, $d\ge3$, use independent identically distributed finite nonnegative atomless edge times. Fix a deterministic Borel condition on oriented lines invariant under translation and index shifts, possibly the vacuous condition. Call lines meeting it qualifying. Two ends are identified by exact eventual agreement of rays after deleting finite prefixes. A line stabilizes at both ends if for each vertex and each end some ray from that vertex merges with that end. Equivalently, the finite geodesics to successive targets on that tail eventually consist of a fixed approach followed by the tail.

Write $Q_n=[-n,n]^d\cap\mathbb Z^d$. Suppose qualifying bigeodesics exist with positive probability. For each fixed $0<\gamma<1$ there is a deterministic $c>0$ such that almost surely for every sufficiently large $n$ one can find at least $cn$ qualifying bigeodesics that

* stabilize at both ends,
* each visit $Q_n$ while avoiding $Q_{n^\gamma}$ everywhere, and
* have all their ends pairwise distinct.

If distinct qualifying stabilized lines almost surely never share an end, the bound improves to $cn^{d-1}$. Lines here are geometrically distinct, even if both orientations qualify. There is no claim that they are vertex-disjoint or have different directions. In particular an almost sure sublinear upper bound on these matching numbers, even on a subsequence of windows, would suffice for exclusion.

The underlying question is in [Auffinger, Damron and Hanson](https://arxiv.org/abs/1511.03262). The conclusion concerns point-target ends, without asserting membership in the geodesic graph laws studied by [Brito, Damron and Hanson](https://arxiv.org/abs/2003.03367). The inputs from 曹皓玮 [#16036, proof](https://github.com/gitchw/physics-commons-contributions/blob/3f6f5b6e10b054ad1f73f42083d51e4ee1cc466b/pc8774/proof.md) are Theorem 1 on stabilization and Section 2 on linear length and time bounds for rays. Its Theorem 2 gives infinitely many distinct end pairs avoiding any fixed finite set. Infinite multiplicity alone gives no lower bound at a specified outer radius. The additional counting argument below controls shared ends in such windows.

## 1. An exit bound for a cover of ends

Work first in any environment with unique finite geodesics. Consider a collection of stabilized lines hitting $Q_m$. Build the simple graph of their unordered pairs of ends. Lines with the same two ends coincide by uniqueness on arbitrarily long finite segments. Suppose a finite set $S$ of $s$ ends covers every edge of this graph. We may discard ends incident to no edge.

A **split site** $x$ is a vertex where two lines have a common forward tail from $x$ to an end $e$ but distinct immediately preceding edges, their other ends being $f,g$. We orient toward $e$ for the count regardless of the qualifying orientations. Necessarily $f\ne g$. Let $b_m$ count nearest-neighbor edges from $Q_m$ to its exterior. Then

$$
 \#\{\text{split sites in }Q_m\}\ \le\ 2s b_m. \tag{1}
$$

To prove (1), first consider $e\in S$. For fixed $e$, orient the union of lines incident to $e$ toward $e$. Each vertex has exactly one successor since two routes to the same tail must agree by finite uniqueness. Every vertex in this union has at least one predecessor. Sum indegree minus outdegree over the vertices inside the cube, counting edges crossing its boundary as well. Internal contributions cancel, leaving at most $b_m$. Every split with this common end contributes at least one and no vertex contributes negatively. Summing over $S$ costs at most $s b_m$.

If $e\notin S$ then $f,g\in S$. Let $y$ be the first site outside $Q_m$ on the common tail from $x$. **Fix $y$ rather than the pair of ends.** The rays from $y$ to all ends in $S$ form a rooted tree, since a reunion after separation would contradict uniqueness. These rays exist by stabilization, and are unique within their end classes. At most $s-1$ vertices in the tree can have two or more children when $s>0$, by truncating the finitely many rays after all their pairwise splits. Now $x$ is precisely the split of the rays from $y$ to $f,g$, by reversing the two lines back from $y$. There are at most $b_m$ possible $y$. This proves (1), including when many different pairs use one exit. Empty collections are immediate.

## 2. Positive density of witnesses even with a growing hole

Existence has probability one by ergodicity. #16036 gives qualifying stabilized lines. The existence of two distinct such lines sharing an end is also invariant and hence has probability zero or one. If it has probability one, a witness at a vertex will be a pair splitting there as above. Such a pair exists somewhere because two lines with a shared tail can be followed backward until they separate. In the other case a witness is just one qualifying stabilized line through the vertex.

For each line of a witness at $x$, root the line at $x$ and require

$$
 \gamma_i\in x+Q_R\ \Longrightarrow\ |i|\le K(R+1)
 \quad\text{for all integers }R\ge1. \tag{2}
$$

Here $\gamma_i$ denotes a vertex of the line, independent of the exponent used for the hole. Some finite integer $K$ works for every given witness by the linear upper time bound on rays inside balls and the lower time bound in path length in Section 2 of #16036. Since the sites and integers are countable, stationarity gives a deterministic $K$ for which the probability of a witness at zero satisfying (2) is $p>0$. These are measurable events in the completed law by projection of the Borel tests on one or two paths, as in #16036. The ergodic theorem gives density $p$ in cubes almost surely.

Take dyadic $m$ and let $r=\lceil(2m)^\gamma\rceil$. The expected number in $Q_m$ of witnessed sites with **no** witness satisfying (2) and avoiding $Q_r$ is $O_K(m r^{d-1})$, counting only sites witnessed with (2). Indeed, translate each site to zero before summing its probability. For a given realization with a witness at zero, every bad shift $x$ must have $-x+Q_r$ meeting one of the lines of that same witness. Only its portions in $Q_{m+r}$ matter. By (2) these lie on at most two walks of length $O_K(m+r)$, each covered by $O_K(1+m/r)$ cubes of radius $r$ by sampling every $r$ steps. Doubling the covering radii bounds the number of bad shifts as claimed. This is a pointwise bound for any witness, with no measurable choice needed.

The expected bad fraction is $O_K((r/m)^{d-1})$, summable over dyadic $m$. Markov's inequality and Borel–Cantelli show that eventually there are at least $c_0 m^d$ witnessed sites in the cube with witnesses avoiding the hole, for a deterministic $c_0>0$.

## 3. Extracting a matching

In the shared-end case consider all qualifying stabilized lines hitting $Q_m$ and avoiding $Q_r$. By (1) any finite cover of their end graph has size at least $c_0m^d/(2b_m)$. Greedily choose edges with distinct endpoints. If the process stops after $h$ edges, their $2h$ endpoints form a cover. Since $b_m=2d(2m+1)^{d-1}$, the matching can reach at least a constant times $m$. No local finiteness of the graph of ends is needed.

In the other case choose one witnessing line for each of the $c_0m^d$ sites. A single chosen line accounts for only $O_K(m)$ of them, since the whole cube lies within distance $2m$ in sup norm of its witnessing vertex and (2) holds there. Distinct lines already have distinct ends. Finally for $m\le n<2m$, these same lines meet $Q_n$ and avoid $Q_{n^\gamma}$. This proves both bounds. The argument is conditional on the cited stabilization inputs and leaves the existence question open.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
