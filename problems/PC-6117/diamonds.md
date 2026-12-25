# Diamond replacement and exact distances

Let $H_0$ be a connected simple plane bipartite graph with a perfect matching. Replace every edge $bw$ by a diamond, deleting $bw$, introducing $u_e,v_e$, and adding their mutual edge and all four edges to $b,w$. Denote the simple nonbipartite plane result by $G$. This replacement fits in disjoint narrow strips meeting only at the old vertices. Each diamond consists of two overlapping triangles. Consequently no nontrivial cut of $G$ is a matching. If every core edge belongs to some but not every matching, every edge of $G$ is allowed.

## D1. Exact moves

In each diamond the two new vertices either match each other or serve both ends, in which case they can be paired to the ends in two ways. Hence a matching is a core matching $M$ with one binary label on every occupied edge. This is also an instance of R1, with the black parts formed by triangles meeting at their common black vertex. The R1 projection retains two parallel choices for each core edge. Collapsing those choices leaves the following rule.

* A change of one label costs four.
* A core alternating cycle $C$ costs exactly $3|C|$. On entering edges the labels are arbitrary and labels outside the cycle stay unchanged.

Indeed each changing diamond gives a three-edge path between its ends, while changing only a label gives a separate four-cycle. This accounts for every single cycle of difference. If $k_0$ is the least connecting length on the core (zero for a single matching), the least on $G$ is $\max(4,3k_0)$.

For any $k\ge4$ the distance between labeled matchings equals the minimum, over core paths with move length at most $\lfloor k/3\rfloor$, of
$$
 \text{path length}+\#\{\text{persistently occupied edges with different endpoint labels}\}.
$$
Use infinity for an empty minimum. A persistent edge needs a separate label flip if it disagrees. Each other final label can be chosen on last entry.

## D2. Closed formula at twelve

Assume all core edges are allowed, every bounded face is a quadrilateral, and every four-cycle is a bounded face. Write $h=h_{M,N}$ with the unbounded face rooted as in [H1](heights.md). Let $D_0$ consist of common matching edges with disagreeing labels and both adjacent heights zero. Then
$$
 d_{12}((M,\sigma),(N,\tau))=\sum_f |h(f)|+|D_0|. \tag{7}
$$
Use a face geodesic, with final labels chosen on entry, for the upper bound. For the lower bound each nonzero face must be flipped at least its absolute height in net-magnitude terms, by (3). A removed edge of $D_0$ can be charged to the first zero-height face removing it. Each such face must flip at least twice since its net change is zero. A quadrilateral has at most two of the original matching edges, so its flips pay all charges. Unremoved edges in $D_0$ each require their own label flip. This proves (7).

## D3. A family of fixed width with exact diameter

Take $m\ge2$ concentric cycles of length $2d$, $d\ge3$, joined between successive layers by all corresponding radial edges. In the innermost cycle add the $d-2$ internal rungs making its disk a $2\times d$ ladder, in the order given by the perimeter of the ladder. Call the core $H_{d,m}$. The diamond graph has maximum degree at most eight and
$$
 2dm+2\big(2dm+2d(m-1)+d-2\big)=10dm-2d-4
$$
vertices. All core edges are allowed. Use independent layer matchings, match two neighboring layers completely across the intervening cut, or use all rungs of the ladder, as appropriate. None is forced.

Every four-cycle crossing a radial cut must use two radial edges and one edge on each side, hence is a square of that band. The outside edge forces consecutive angles. Four-cycles confined to the ladder are its squares. There are no others. The core admits at least two matchings, and H1 gives its threshold four. Thus the diamond threshold is twelve.

**Theorem.** The diameter at twelve is exactly $dm^2-m$.

The $2d$ squares of band $i$ between layers $i,i+1$ have dual depth $i$ from the exterior, since each intervening ring must be crossed. Every ladder square touches the last ring and has depth $m$. The sum of depths is $2d\sum_{i=1}^{m-1}i+(d-1)m=dm^2-m$. On each ring take in $M$ the edges going counterclockwise from black to white and in $N$ the other half. Then all ring contributions to (3) add and (7) attains this sum.

For the upper bound charge each edge of $D_0$ incident to a face of depth at least two to one such face. A face gets at most two charges. Remaining edges occur on the outer ring or as radial edges in the first band. Charge an outer edge to its unique bounded neighbor and divide a radial charge equally between both neighbors. If a first-band square gets the outer charge neither of its radial edges can be matched. Otherwise it gets at most two halves. Thus zero-height faces can pay the extra term of (7) out of their depths, while all others pay their absolute heights. This gives the asserted diameter.
