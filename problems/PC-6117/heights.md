# The planar tests

Throughout, work on one connected component of $H$ from [R1](reduction.md) in a plane bipartite embedding, with all edges allowed. A single forced edge has no projected move. Its two local spaces must be connected at the budget under consideration. A component of two vertices and several parallel edges counts as nontrivial.

## H1. Background on faces

We include the elementary height argument to specify conventions for parallel edges and pinned faces. For the orientation results behind this argument see [Zhang, Qian and Zhang](https://arxiv.org/abs/1706.00970), [Flip Distances Between Graph Orientations](https://doi.org/10.1007/s00453-020-00751-1) and [Zhang and Qian on forbidden faces](https://arxiv.org/abs/2011.07481).

In a nontrivial component no edge is forced, since otherwise its endpoints have no other allowed edge. There is no cut vertex. Indeed, deleting a vertex leaves one odd component and possibly even components, by existence of a perfect matching. All its incident edges must lead to the odd component by allowedness. Thus each face boundary is a simple cycle, with digons allowed.

Fix a root face $o$. For matchings $M,N$ use the reference direction black to white and define the integer height $h=h_{M,N}$ by
$$
 h(o)=0,\qquad h(L_e)-h(R_e)=1_M(e)-1_N(e).
 \tag{3}
$$
It exists since the right side is a circulation, equivalently a signed sum of the oriented cycles of the difference, each contributing a signed unit on the side away from the root. The dual is connected, giving uniqueness.

Direct the edges of $M$ black to white and the others in reverse. Every edge lies in a directed cycle by comparison with a matching giving the opposite status to it. Hence the orientation is strongly connected. The dual directed from actual right to actual left is acyclic, since a directed simple dual cycle would give a directed cut. Along every such arrow the height increases by zero or one. At a positive maximum take a sink within the maximum set, necessarily a global sink. Its face is directed counterclockwise with the root drawn outside. Flipping it lowers precisely this height by one. At a negative minimum a source works in reverse. Iteration reaches $N$ in
$$
 \sum_f |h(f)|\ \le\ \sum_f {\rm dist}_{H^*}(o,f)
 \ \le\ F(F+1)/2
 \tag{4}
$$
moves for $F$ nonroot faces. The last inequality follows by listing vertices in breadth-first order. This is shortest using just nonroot faces since a step changes one coordinate by one. **Every face of initial height zero stays untouched.**

## H2. A uniform sufficient bound even with disconnected local spaces

For the current $k$ put $d_{B,k}(p,q)=\max_{A,D}c_B(p,A;q,D)$, with the two components chosen independently. If on every face $f\ne o$ we have
$$
 |\partial f|+\sum_{B\in\partial f}d_{B,k}(p_f(B),q_f(B))\le k, \tag{5}
$$
the whole lifted flip graph on this component is connected. The two ports refer to the incident pair of boundary edges, in either order.

Indeed there is a face walk between any two projected matchings by H1. Arrange also that each vertex changes its matched edge at least once. For each vertex needed, detour to a matching changing its original incident edge and back, before the main walk. Such matchings exist by absence of forced edges. At each touch of a vertex, (5) allows any new local component, given any old one. Use the last touch to set the target component. R2 completes the proof.

With connected local spaces the sufficient bound becomes the maximum of the local connectivity bound and all nonroot $w(\partial f)$. No detours are needed and (2) applies directly to the geodesic (4). For instance, a face-length bound $b$ and a bound $s$ on local transfer lengths give $k=\max(a,b(1+s))$. One can also just test (5) at an assigned constant on named families of large parts.

## H3. Exact test with exceptional faces

Assume the connected local spaces of R3, at budget $k$. Put every face with $w(\partial f)>k$ in $X$. Extra marked faces are harmless. Take a root $o\in X$, adding one if necessary. Fix a reference matching $N$. Label a matching by the values $t_f=h_{M,N}(f)$ on $X$. Equal labels give a connected fiber under affordable facial flips, by applying (4) to the difference. Across these fibers arbitrary short cycles can matter.

Here are explicit instructions for the complete graph of labels after contraction. Keep a directed graph on **all** faces for constraints $h(v)-h(u)\le b$, represented by an arc $u\to v$ of length $b$. The two constraints per edge are
$$
 -1_N(e)\le h(L_e)-h(R_e)\le 1-1_N(e).
$$
They characterize matching heights amongst integers. In fact the resulting zero-one edge indicators automatically have sum one at each primal vertex by telescoping. Let $D$ be the shortest directed path distances. The feasible labels are exactly
$$
 t_o=0,\qquad t_v-t_u\le D(u,v)\quad(u,v\in X),\qquad t\ \text{integral}. \tag{6}
$$
Necessity is immediate. To extend labels to the other faces use $h(z)=\min_{u\in X}(t_u+D(u,z))$. All arcs are then respected and the marked values agree.

For every simple even cycle $C$ with $w(C)\le k$, consider each of its two alternating prescriptions separately. Force the corresponding edge indicators to zero and one by tightening the two inequalities on each cycle edge to equality at its prescribed difference. Discard the prescription if there is a negative cycle. Otherwise compute $D_C$ using these modified lengths. Exactly the labels satisfying (6) with $D_C$ admit this prescription, by the same extension formula. From each such label add the edge that shifts all marked faces on the side of $C$ away from the root by the signed unit in (3) for toggling the prescription. This sign can be found on any crossing of $C$. Ignore loops.

**Conclusion.** The components of this finite label graph correspond bijectively to the true components upstairs. Indeed the construction records every projected move and witnesses each recorded edge by an extendible matching. The fibers are connected and R3 lifts the steps. For fixed $k$ and fixed number of exceptions this takes polynomial time given the partition and the local connectivity premise. Truncated local costs can be computed as in R3, cycles have at most $k$ edges and each height is bounded by $F$ in absolute value. No enumeration of all matchings is necessary.

For two marked faces the labels form an interval of integers. Each feasible separating prescription supplies an interval of edges between consecutive integers. Connectivity is equivalent to covering every gap. This one-dimensional test cannot in general be applied pair by pair in higher dimension, as shown by the [prisms](prisms.md).
