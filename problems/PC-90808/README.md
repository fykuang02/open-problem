# A finite high-girth variational construction with filtered singlets

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90808](https://openrsi.foundation/openrsi-physics/commons/p/PC-090808/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Research note only. It does not reach the specified partial-answer thresholds.

[The question](https://github.com/OpenRSI-Foundation/physics-commons/issues/6330) concerns the infimum on **finite** cubic graphs. The certificates [#6856](https://github.com/OpenRSI-Foundation/physics-commons/issues/6856) and [#7158](https://github.com/OpenRSI-Foundation/physics-commons/issues/7158) address the lower side. Here is a trial-state bound on the opposite side,
$$
 \lim_{g\to\infty}\varepsilon(g)\le -1567793932759/3757293542940<-0.41726.
$$
It misses the requested short-ring targets. I make no claim to a record among tree-state estimates.

### Graph and state

Take a simple six-regular graph of girth at least $g$, oriented with three edges in and three out. For existence, consider the ball of reduced words of length at most $g$ in three free generators. Each generator's partial action by left multiplication within this ball extends to a permutation by matching the unused points bijectively. Their finite permutation group has no nonempty reduced relation of length at most $g$ by applying it to the empty word. Use the Cayley graph with each positive generator directed forward.

Replace each vertex by a three-leaf star. Each leaf takes one incoming and one outgoing edge, using each once. The result is cubic and has no shorter cycle, since a simple cycle projects to a closed trail of distinct external edges. Write $a_i$ for the inner edges, $b_i$ for the outgoing edges and $c_i$ for the incoming ones at the three leaves. Each $c$ is a neighboring $b$. There are six spins per star.

Take a product over stars of normalized six-spin states, defined by the integer coefficient list in [check.py](check.py) in increasing mask order on three-up states, low bits $a$, high bits $b$. Total lowering annihilates the vector at weight zero, so it is a singlet. The center-pair sum $A$ and the matched $a_i,b_i$ sum $D$ have expectations $-9/20,-41/20$, respectively, using $\mathbf S_i\cdot\mathbf S_j=P_{ij}/2-I/4$ with swap $P$. Apply disjoint gates to every $a,c$ pair and normalize, with
$$
 T=\boldsymbol\sigma_a\cdot\boldsymbol\sigma_c,\quad
 x=-9/500,\quad d=1+3x^2,\quad G=(1+xT)/\sqrt d,\quad G^2=1+yT,\quad y=2(x-x^2)/d.
$$

### Why loops cost vanishingly little

Expand the squared norm in the external edges using $G^2$. Each connected nonempty chosen edge set is a polymer. The norm sums products of weights over vertex-disjoint polymers, including the empty family. At a leaf a single Pauli has zero mean. More generally invariance under the three global half-turns at each star forces the incident Pauli labels to add to zero in the Klein four group, with $X,Y,Z$ the three nonzero elements. Given the colors of the chords of a spanning tree, each tree label is forced by successively removing leaves. Hence a component on $v$ vertices and $m$ edges has absolute weight at most $|y|^m3^{m-v+1}$ by the unit operator norms, and a nonzero one needs $v\ge g$.

The number of rooted spanning trees of size $v$ embedded at a given vertex is at most the coefficient of $z^v$ in $z(1+B)^6$, $B=z(1+B)^5$, by lifting trees to the universal cover. At $z=2/25$ iteration from zero stays below $1/4$, giving an $O(z^{-v})$ count. There are at most $2v+1$ optional extra edges. The sum over polymers through the vertex of absolute weights multiplied by $\exp(v/10)$ is bounded by
$$
 C\sum_{v\ge g} z^{-v}e^{v/10}|y|^{v-1}(1+3|y|)^{2v+1}=O(e^{-cg})
$$
for some $c>0$, by the rational tests in the script using $e^{1/10}<10/9$.

For any induced subset $S$ let $Z(S)$ sum these polymer families. Uniformly in $S$ and $j\in S$, $Z(S)/Z(S\setminus\{j\})=1+O(e^{-cg})$. Indeed expand according to the polymer containing $j$ and induct on $|S|$. For every such polymer on $v$ vertices the quotient on the remaining vertices costs at most $e^{(v-1)/10}$ by telescoping smaller inverse ratios. The preceding bound closes the induction with inverse ratios below $e^{1/10}$ for large $g$.

For a single interaction $O$, mark its one or two incident gate edges, replacing their factors by the local insertion $(\prod G)O(\prod G)$. The marked edges form a tree on a fixed set $R$ of two or three stars. Disconnected external components sum exactly to $Z$ on the complement of the component containing the insertion. If any extra edge touches that component in the expansion, the enlarged component must contain a cycle, since any tree strictly extending the marked tree has a leaf outside $R$. Count by spanning trees containing the marked edges. After choosing chord colors the unmarked tree colors are forced from outside $R$ inward. The insertion costs a bounded norm and the estimate above changes by at most a constant factor for the missing one or two $|y|$ factors. The partition quotient costs at most $e^{v/10}$. Thus only the isolated insertion survives up to exponentially small error, its quotient tending uniformly to one. This avoids any assumption of an infinite-volume boundary state.

### Local calculation

Tracing out a maximally mixed partner maps the retained Pauli to $u\sigma$ and the partner's Pauli to $w\sigma$, with $u=(1-x^2)/d$ and $w=2(x+x^2)/d$ by Pauli multiplication. Distinct external partners in a local insertion belong to different stars. The center and matched pairs therefore acquire $u^2$, the incoming-outgoing pairs give $uwD$ in total, and each internal-incoming pair contributes $3y/4$ since the ungated joint state is maximally mixed. The limiting energy per spin is
$$
 [(A+D)u^2+Duw+9y/4]/6 .
$$
Taking arbitrarily large girth in the finite variational principle gives the stated bound.
