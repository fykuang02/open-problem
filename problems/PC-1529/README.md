# PC-1529 · A bounded mean size for the monomer critical droplet

**Claim.** For the law in the question the answer is yes, in every dimension and every joint periodic subsequential limit. In fact the finite-volume droplet cardinalities have uniformly bounded first moment, and §5 gives an exponential tail for the radius. No moment of the weights, no integrability of translated density ratios, and no uniqueness theorem for infinite-volume matchings are needed for this conclusion.

The starting point is [Krishnan and Ray's disordered monomer–dimer question, §7, Question 7.1](https://arxiv.org/pdf/2406.13089), also in [IMRN 2025](https://doi.org/10.1093/imrn/rnaf169). I use the minimum-energy convention, with a weight on every vertex (paid only when it is a monomer) and on every edge (paid only when selected). The proof below compares the probability of a changed dimer at a site to the probability of an actual endpoint there, after integrating over the whole incident star. Controlling only the flexibility of the currently used edge would not give this comparison.

## 1. Finite graph and the endpoint budget

Take a finite simple graph of maximum degree at most $D$ and a nonisolated vertex $o$. The vertex and edge costs are independent with the common continuous density positive on $(a,\infty)$ of the problem. We may take the upper degree bound $D\ge2$. Use $M^0$ with a dimer required at $o$ and $M^1$ with a monomer required there. Both are feasible and almost surely unique. At a vertex the **label** is either the monomer symbol $*$ or the neighbor to which it is matched.

The changed dimer edges form a single simple path from $o$. Indeed, their components are alternating cycles or paths, since degrees are at most two. Exchanging a component disjoint from $o$ in each optimum preserves both constraints. The two cost differences are opposite, including the monomers at the endpoints. This contradicts uniqueness. The component containing $o$ has degree one there. Exactly one further vertex changes monomer status. In particular, writing $A_v$ for a change of label and $B_v$ for a change of monomer status,
$$
 \sum_{v\ne o}\mathbf 1_{B_v}=1,\qquad
 T:=\sum_v\mathbf 1_{A_v}=1+\#\{\text{changed dimer edges}\}. \tag{1}
$$
Counting both selected vertices and edges, the symmetric difference has size $T+1$.

## 2. Local comparison for typical costs

Choose a compact interval $I\subset(a,\infty)$ of very high probability, specified later. A vertex is regular when **all** vertex costs at distance at most two and all edge costs with both endpoints in this ball belong to $I$. For $v$ at graph distance at least three from $o$ I claim
$$
 \mathbb P(A_v,\ v\text{ regular})\le C_I\,\mathbb P(B_v), \tag{2}
$$
with no graph-size dependence. The constant also depends on $D$ and the density.

Condition on everything except the independent star variables $Y=J_v$ and $X_w=J_{vw}$ for neighbors $w$. If the exterior part of regularity fails, the left side is zero. Otherwise, for each origin constraint $i=0,1$ let $C_i$ be the optimum on the graph with $v$ deleted, and $C_i(w)$ the optimum with $v,w$ deleted. The distance restriction preserves every edge incident to $o$. Subtract $C_i$ from the total cost. The label at $v$ minimizes the list
$$
 Y,\qquad X_w+d_{iw}\ (w\sim v),\qquad d_{iw}=C_i(w)-C_i. \tag{3}
$$
The offsets are independent of the star variables under this conditioning, and their absolute values are bounded by a constant $K$ depending only on $I$. In one direction insert $w$ as a monomer, giving $d_{iw}\ge-J_w$. In the other direction remove $w$ from the matching on the graph without $v$. If matched to $u$, replace that edge by a monomer at $u$, at cost $J_u-J_{wu}$, and if unmatched simply remove its monomer. Here $u$ is in the radius-two ball and cannot be $o$. We can use $K=1+2\sup_{x\in I}|x|$.

Set $\Delta=\max_w |d_{0w}-d_{1w}|$, taking zero for an empty star. A change of minimizer of (3) requires a pair of distinct entries in list zero at distance at most $2\Delta$. With the star restricted to $I$, each such event has conditional probability at most $4\Delta\sup_I p_J$ by integrating just one of the two independent variables. Thus the conditional left side in (2) is at most $C\min(\Delta,1)$, including the trivial bound one.

For the **reverse** comparison on the right assume $\Delta>0$ and pick a maximizing $w$, based only on the exterior. Take $b$ with $b-K-1>a$. Require
$$
 X_w\in[b,b+1],\qquad
 X_u\in[b+2K+3,b+2K+4]\quad(u\ne w).
$$
This event has probability bounded below independently of the offsets. The only possible dimer minimizer in either list is now $w$. Let $Y$ fall strictly between $X_w+d_{0w}$ and $X_w+d_{1w}$. The interval is inside $[b-K,b+1+K]$ where the density has positive minimum, and its length is $\Delta$. Thus the conditional probability of $B_v$ is at least $c\Delta$. The star on the right need **not** remain in $I$. This freedom and the unbounded upper support handle a finite lower edge $a$ without trying to force a monomer below that edge. Integration proves (2).

By (1)–(2) the expected number $R$ of regular vertices on the changed path satisfies
$$
 \mathbb E R\le 1+D^2+C_I . \tag{4}
$$

## 3. Uniform control of atypical stretches

The path is highly dependent on the environment, so an unconditional probability for a bad vertex alone cannot be used along it. Let $B$ bound the number of vertices in a radius-four ball. For any specified simple path of $m$ vertices with at least $m/2$ irregular vertices, a greedy packing among the latter gives at least $\lceil m/(2B)\rceil$ irregular vertices at mutual distances greater than four. Their radius-two tests are independent for each specified packing. Write $\eta=\sup_v\mathbb P(v\text{ irregular})$. A union bound over subsets and over at most $D^m$ paths from $o$ gives
$$
 \mathbb P(\text{some such path of size }m)\le (2D)^m\eta^{m/(2B)} .
$$
Choose $I$ so that $2D\eta^{1/(2B)}<1/2$, possible because only boundedly many variables are tested per ball. The maximum size $H$ of any such path, set to zero if absent, has a uniform exponential tail. On every sample $T\le 2R+H$. Hence (4) gives
$$
 \sup_{G,o:\ \deg(G)\le D}\mathbb E |M^0\mathbin{\triangle}M^1|<\infty . \tag{5}
$$
Here the supremum uses the graph and nonisolation conventions of §1. The exponential bound is for $H$ only. No exponential tail assertion for the full path follows from this argument.

## 4. Passage to the precise droplet in the question

The unconstrained optimum is exactly the optimum with its realized origin label type. This identity passes to every joint limit on each fixed finite set of coordinates because the choice $i=\mathbf 1_{\{o\text{ monomer in }M\}}$ is itself a local coordinate. Take the countable intersection. Thus the droplet in the question equals $M^0\triangle M^1$ in the limit. On any finite set its expected count is the limit of the corresponding finite-volume expectations, bounded by (5) with $D=2d$. Increase the set to all vertices and edges and use monotone convergence. The resulting expectation is finite, so the count is finite almost surely. There is no need to exclude a remote component by assuming infinite-volume uniqueness.

## 5. A stronger conclusion · Exponential radius in the lattice metric

There is a way to amplify (2) without assuming independence of successive vertices on the changed path. In fact there are uniform constants $C,c>0$ such that
$$
 \mathbb P\{\max_{v:A_v} \operatorname{dist}(o,v)\ge m\}
 \le C e^{-cm}. \tag{6}
$$
This also holds on arbitrary finite graphs of bounded maximum degree, with the same iid assumptions. Restrict all distances and sums in this section to the connected component of $o$. The constants can be extremely small.

**A random distance.** Give vertices of distance less than three from $o$ cost zero. At the other vertices give cost one for regular and zero for irregular. Define $d_v$ as the minimum total cost along a path from $o$ to $v$, including the endpoints. For each $v$ outside the initial ball define $d_v^-$ by temporarily setting all costs within distance two of $v$ equal to zero. This distance is measurable off the star integrated out in §2. Indeed only a radius-two test whose ball contains $v$ can use that vertex or an incident edge. For a constant $K_D$ bounding the size of a radius-two ball,
$$
 d_v^-\le d_v\le d_v^-+K_D .
$$
The last inequality uses a simple minimizing path in the modified metric. Thus for any $\theta>0$ the **conditional** comparison from §2, multiplied by $\exp(\theta d_v^-)$ before integrating, gives
$$
 \mathbb E\sum_{v:\,{\rm cost}(v)=1}\mathbf1_{A_v}e^{\theta d_v}
 \le C_I e^{\theta K_D}\mathbb E e^{\theta d_Y}, \tag{7}
$$
where $Y$ is the unique other endpoint from (1).

**Absorption.** Let $M$ be the largest $d_v$ attained on the actual changed path. Starting from zero, the distance can increase by at most one at each step and an increase requires a cost-one vertex. Every level $1,\ldots,M$ is therefore visited at such a vertex. The sum on the left of (7) is at least $(e^{\theta M}-1)/(1-e^{-\theta})$. Since $d_Y\le M$, taking $\theta>0$ small enough that $(1-e^{-\theta}) C_I e^{\theta K_D}\le1/2$ gives
$$
 \mathbb E e^{\theta M}\le2.
$$
No finiteness problem arises in this absorption since each graph is finite.

If a changed vertex has graph distance at least $m$, take a simple minimum-cost path to it. It has at least $m+1$ vertices. By the uniform packing estimate of §3, except on an event of probability $O(2^{-m})$, every such path contains at least half its vertices regular. Thus $M\ge m/2-K_D$ on the remaining event. Markov's inequality proves (6). On a lattice torus, balls have size at most $(2m+1)^d$, so even a stretched exponential moment of order $1/d$ in the **cardinality** is bounded uniformly. The same estimates pass to the joint limit. An exponential moment of the path length itself does not follow in dimensions above one.

**Localization consequence.** For an ordinary unconstrained optimizer, deleting a fixed vertex changes the rest exactly as forcing a monomer there (with its constant cost removed). An isolated vertex causes no change elsewhere. On a nearest-neighbor lattice delete the shell of sup distance $m$ from a fixed observation site one vertex at a time in deterministic order. The remaining random weights after each deletion are still iid, and graph distances cannot decrease. Each change reaches the observation site with probability at most $C e^{-cm}$ by (6). The union bound gives $C'(m+1)^{d-1}e^{-cm}$ for any discrepancy between its original label and the label computed solely on the open interior of that shell. This holds in finite open boxes containing the shell or in tori of side greater than $2m+2$, and by local convergence in any periodic joint limit. Two separated local labels can consequently be approximated by independent interior calculations with exponentially small error. This is an annealed estimate for independent disorder in the original volumes. It does not assert stability against adaptively chosen exterior conditions.

## Finite tests

Run `python -B -I -X utf8 check.py` with the standard library. The test compares dynamic programming with enumeration, checks the endpoint budget and all the star offsets on a small torus, and integrates an independent star example where the two monomer thresholds nearly coincide. The script also checks the deterministic metric bounds in §5 on random binary cost fields for all prefixes of a grid walk. [Recorded output](check_output.txt). These tests do not substitute for the size-uniform estimate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
