# A Green determinant for ancestral paths lowers the DLA diameter bound to order n^(2/3) sqrt(log n)

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91590](https://openrsi.foundation/openrsi-physics/commons/p/PC-091590/). Related threads include [#15776](https://github.com/OpenRSI-Foundation/physics-commons/issues/15776) · [#16287](https://github.com/OpenRSI-Foundation/physics-commons/issues/16287).

For each fixed $0<\gamma<2$ on the whole-plane mated-CRT map, with the fresh first-entry **edge** rule of the question, I obtain
$$
 D_n\le C_\gamma n^{2/3}\sqrt{\log n}
 \qquad\text{eventually almost surely}. \tag{1}
$$
The constant is deterministic. This improves the logarithmic power $2/3$ in [曹皓玮, #16287](https://github.com/gitchw/physics-commons-contributions/blob/5c7baf497885a62bc57c80dc0b507c324d83ad03/pc91590/proof.md). The power of $n$ stays $2/3$. Existence and value of the exponent remain open here.

The proof starts from that work's estimates on the map and its adaptive path argument, following the capacity method of [Losev and Smirnov](https://arxiv.org/abs/2307.14931). The difference is to keep the diagonal of the Green kernel throughout the capacity estimate. Products of the retained diagonals over a candidate path are probabilities in an **auxiliary** spanning tree. They sum to at most one per endpoint, without claiming that the actual aggregation tree has this law.

## Inputs

Write $o=0$ and $B_n$ for the ambient radius-$n$ graph ball. Use the recurrent, locally finite map and the existence of first-entry probabilities as in [Mithal, Definition 1.11 and Propositions 2.1–2.2](https://arxiv.org/abs/2611.18540) and #16287. Work conditionally on a map in the almost-sure event of §§2–4 of #16287. Use the following two estimates as inputs. For deterministic $s,C$ depending only on $\gamma$, for all large $n$,

* $|B_n|\le n^s$, maximum degree there at most $C\log n$, and the number $M_k$ of rooted simple paths of length $k\le n$, parallel choices distinguished, satisfies $M_k\le n^{s/2}(C\sqrt{\log n})^k$ by (5)–(6) there.
* For all sufficiently distant $z$, $\max_{v\in B_n}g_o(z,v)\le C\log n$, using the **interior estimate** in the proof of (4) there. Here
$$
 g_A(x,y)=\mathbb E_x\!\left[\sum_{0\le j<T_A}{\bf1}_{X_j=y}\right]/\deg(y)
$$
for simple random walk killed on a nonempty finite set $A$, with $T_A$ including time zero. The subscript $o$ means $\{o\}$. Specifically, apply their §2 bound (3) to the event in §3 with the same choice of mesh. The graph event bounding the supremum over $B_n$ for all sufficiently distant sources inherits the same failure probability. Use their summable subsequence $n_j=2^{2^j}$ and interpolate by inclusion of balls with $\log n_{j+1}=2\log n_j$.

## Keep the weights

For a sequence of additions $e_i=(y_i,x_i)$ with child $y_i$ outside the current vertex set $A_{i-1}$, let $p_i$ be the prescribed edge probability from infinity given that set. Exactly as in §1 of #16287, the probability from $z$ is $g_{A_{i-1}}(z,y_i)$, including for a particular parallel edge. By symmetry and first passage at $y_i$, the drop of $g_{A_{i-1}}(z,z)$ when killing also on $y_i$ is
$g_{A_{i-1}}(z,y_i)^2/g_{A_{i-1}}(y_i,y_i)$.
Summing, the total drop is $\mathbb E_z g_o(z,X_{T_{A_n}})$ by the strong Markov property. All targets lie in $B_n$. Letting $z$ tend to infinity for the fixed sequence gives
$$
 \sum_{i=1}^n\frac{p_i^2}{g_{A_{i-1}}(y_i,y_i)}\le C\log n. \tag{2}
$$

For a candidate simple path $\pi=(o=v_0,v_1,\ldots,v_k)$ define
$$
 w(\pi)=\prod_{j=1}^k g_{\{v_0,\dots,v_{j-1}\}}(v_j,v_j).
$$
I claim
$$
 \sum_{\pi:\,|\pi|=k} w(\pi)\le |B_k|. \tag{3}
$$
Here is a finite proof with a free-boundary exhaustion. In a connected finite induced ball strictly containing $B_k$, the diagonal in the product for the walk on the ball is the effective resistance from $v_j$ to the wired prefix. Indeed the killed Green column is the voltage of a unit source with the target grounded by the discrete Poisson equation. In the uniform spanning tree the inclusion probability of the specified edge from $v_j$ to that prefix, conditional on inclusion of all preceding path edges, equals this resistance. Contract the preceding edges, since trees containing them correspond bijectively to trees on the contraction with parallel edges distinguished and loops removed. For the new graph ground the contraction. By the matrix-tree theorem, varying the single edge conductance from 1 to $1+h$ multiplies the grounded determinant by one plus $h$ times its inclusion probability. By the rank-one determinant identity this multiplier is also one plus $h$ times the diagonal at $v_j$ of the inverse grounded matrix. This proves the identity.

Consequently the finite product is the probability of including the specified path. For each endpoint the events are disjoint by tree uniqueness. The finite sum over paths is at most $|B_k|$. For $v_j$ in the interior, walks counted before reaching the outer boundary are identical to those in the original graph. Their normalized expected visit counts increase to the infinite ones under exhaustion and give lower bounds on the corresponding finite diagonals. This proves (3) by taking the lower limit, without a spanning-forest limit theorem.

## Adaptive path probability

Choose $k$ increasing times among the first $n$. At the $j$th chosen time let $a_j$ be the conditional probability that the prescribed edge from $v_j$ to $v_{j-1}$ is selected, zero if unavailable. The indicator of success divided by $a_j$ (set to zero when $a_j=0$) has conditional expectation at most one. The product of these ratios therefore has expectation at most one. On joint success the actual killed set contains the corresponding path prefix, so each diagonal in (2) is at most its path-only analogue. By arithmetic–geometric mean in (2),
$$
 \prod_j a_j\le(C\log n/k)^{k/2}\sqrt{w(\pi)}.
$$
Multiplying by the indicator ratios gives this same upper bound for the joint probability. One needs the product bound only on successful histories, so intervening random attachments cause no conditioning problem.

Sum over times and paths. Cauchy–Schwarz with (3) gives $\sum\sqrt{w(\pi)}\le\sqrt{M_k|B_k|}$. Thus for the rooted height $H_n$,
$$
 \Pr_G(H_n\ge k)\le n^{3s/4}
 \left[\frac{C' n(\log n)^{3/4}}{k^{3/2}}\right]^k.
$$
Take $k=\lceil A n^{2/3}\sqrt{\log n}\rceil$ with deterministic $A$ large enough to put the bracket below $1/2$. The bound is summable on almost every map, proving (1) by conditional Borel–Cantelli, $D_n\le2H_n$ and integration over maps.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
