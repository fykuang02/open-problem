# Flips across tight cuts

Let $G$ be a finite loopless graph admitting a perfect matching. In the applications it is simple, plane, connected and nonbipartite. We allow parallel edges during reduction and count a digon as a cycle of length two. A move in $\mathcal F_k(G)$ toggles one alternating simple cycle with at most $k$ edges. All graphs of moves are undirected.

## R1. Input and local tests

Partition the vertices into connected odd parts $B$ with tight cuts. This means that **each perfect matching uses one edge leaving each part**. To check tightness of the whole partition, maximize the number of interpart edges in a perfect matching. It must equal half the number of parts, by counting at least one exit per part. Induced graphs on the parts are also denoted $B$. An endpoint inside $B$ of a crossing edge $e$ is its port $p_B(e)$. The same vertex can serve several edges.

A common source of partitions is a Tutte barrier. If removing $S$ leaves exactly $|S|$ odd components, each of those needs at least one vertex of $S$. This consumes all of $S$, once each. Take the odd components as parts and the vertices in $S$ as singleton parts. Any even components left over match internally and contribute independent flip graphs. This gives a bipartite quotient. Conversely, in constructing graphs, replacing just one color class of a balanced bipartite graph by odd parts automatically enforces tightness if a perfect matching exists.

Contract parts, retaining crossing-edge identities. Delete edges whose ports do not both admit internal perfect matchings after deletion. A perfect matching of this multigraph lifts by independent choices in
$$
 {\cal M}_B(p)=\{\text{perfect matchings of }B-p\}
$$
at the selected ports. Conversely every matching upstairs is obtained exactly once in this way. Delete any remaining forbidden quotient edges, i.e. edges belonging to no perfect matching, testable one edge at a time by deleting its two ends. Call the resulting graph $H$. Each connected component is considered separately, in its own embedding. The separation is also valid for flips, since a forbidden edge could not appear even for one step.

## R2. An exact reduction at a specified budget

For every usable port $p$ take the components $A$ of $\mathcal F_k(B-p)$. Retain the following table. For distinct ports define
$$
 c_B(p,A;q,D)=\min\{|U\triangle V|: U\in A,\ V\in D,\
                   U\triangle V\text{ is a single path}\}.
$$
Use $+\infty$ if empty. For $p=q$ set the cost to zero for identical components and infinity otherwise. The path condition matters when an additional disjoint cycle would switch local components.

A state consists of a perfect matching of $H$ and one current component per part at its selected port. A step changes the matching along one alternating simple cycle $C$, leaves all off-cycle components alone, and chooses new components on $C$ subject to
$$
 |C|+\sum_{B\in C}c_B(p_B,A_B;q_B,D_B)\le k. \tag{1}
$$
Here $p_B,q_B$ refer to outgoing matching choices before and after the change, respectively.

**Theorem.** Contract all internal moves in $\mathcal F_k(G)$, identifying each connected component of those moves to one vertex. With loops and repeated adjacencies suppressed, the resulting graph is exactly the graph of states and steps above. In particular this preserves every connected component, including isolated states after contraction.

**Proof.** With all selected crossing edges fixed, internal choices form a Cartesian product. A single alternating cycle changing a crossing edge visits any changed part through exactly two crossing edges, one of each matching. These are all possible crossings there by tightness. Thus the projection is one simple cycle, and inside each visited part the difference is just one even path between ports, empty for a repeated port. Any extra cycle would be a separate component of the difference. This proves necessity of (1). For sufficiency, prepare an attaining pair in each visited part by internal moves to its first member. Change simultaneously to the second members and change the quotient edges. The concatenation of the paths and crossing edges is one simple alternating cycle, including when some paths are empty. Internal moves can now realize any representative of the new state. $\square$

This test permits arbitrary internal complexity but is most useful with small tables. No assertion of efficient table construction for unrestricted parts is needed.

## R3. Connected local spaces

If all $\mathcal F_a(B-p)$ are connected, for every $k\ge a$ the step cost reduces to
$$
 w(C)=|C|+\sum_{B\in C}\delta_B(p_B,q_B),\qquad
 \delta_B(p,q)=\min_{U\in{\cal M}_B(p),\,V\in{\cal M}_B(q)} |U\triangle V|.
$$
For distinct ports the difference consists of one even path and disjoint cycles. At a minimum no cycle occurs, since replacing the second matching by the first on a cycle removes it. Equivalently $\delta_B$ is the shortest even path length from $p$ to $q$ whose vertex deletion leaves a perfect matching, by using alternate edges on the path. A repeated port costs zero. Hence a quotient path of cycles $C_j$ with $w(C_j)\le k$ lifts using at most
$$
 \sum_j\left(1+\sum_{B\in C_j}d_B\right)+\sum_B d_B \tag{2}
$$
moves, where $d_B$ bounds the local diameters at budget $a$ over the usable ports. This includes the final adjustment. For fixed $k$, to compute the needed truncated costs, enumerate paths up to length $k$ and test the complements for perfect matchings.

A useful further check on $\delta$ is that it need not be estimated by the size of a part. In [the fan construction](fans.md) it is twice a distance in a tree, even when every edge of that tree represents a large graph. In [the wheel construction](wheels.md) at the sharp global budget $K$, the connectivity premise of R3 fails exactly when some rim has $2r_i>K$. Deleting the hub leaves the two alternating matchings on that rim, whose symmetric difference has length $2r_i$. Deleting either designated rim port leaves a space connected by four-edge flips. Thus when all rims have length eight and two decorated columns are adjacent, $K=8$ and R3 applies as well. R2 covers both cases. The sharp threshold in the wheel theorem is unchanged.
