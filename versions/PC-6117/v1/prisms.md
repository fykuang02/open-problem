# Why all exceptional heights can matter jointly

For every $r\ge2$ there is a simple plane bipartite core $J$ of maximum degree four, all edges allowed, with $r+1$ exceptional faces at budget ten. The graph of exceptional height labels is disconnected while **every projection to relative heights on a proper subset is connected**. Here projection identifies label vertices with the same retained differences, keeping all existing edges. The least connecting length is twelve. By [D1](diamonds.md) its diamond replacement gives simple nonbipartite matching-covered examples at budget thirty with threshold thirty-six and degree at most eight. Use the core heights for this statement upstairs, so each projected move has exactly the same effect. 

## Construction in the dual

Take a ring of vertices $a_1,c_1,a_2,c_2,\ldots,a_r,c_r$. Connect every ring vertex to a center $O$ on one side. On the other side put a path $B_1,\ldots,B_{r-1}$ and join each ring vertex to one path vertex. For $r=2$ use just $B_1$ for all four. Otherwise, writing $l=r-1$, the successive destinations around the ring are
$$
 1,1,1,\quad 2,\ldots,l-1,\quad l,l,l,\quad l-1,\ldots,2
$$
with empty ranges omitted. This is the planar layout along the two sides of the path. Every outer region corresponds to a consecutive pair of ring vertices and uses their spokes and, for distinct destinations, the intervening path edge. Thus all regions are triangles or quadrilaterals. They share at most one edge per pair (the two regions at a path edge have disjoint ring endpoints). The plane dual of this drawing is therefore simple. Every drawn vertex has even degree, so that dual is bipartite, as all its faces have even degree.

In the primal graph subdivide the edges dual to $Oc_i$ and $a_ic_i$ to length five, leaving all other lengths one. Call the result $J$. This odd subdivision preserves bipartiteness. A path replacing an edge has either its odd positions matched, using both ends, or its even positions matched, using neither. Thus matchings are in bijection with those on the unsubdivided graph. Heights correspond with the same convention because reference directions and signs of changes both alternate along each path. Crossing a subdivided edge in a flip costs its full length.

## Labels

The reference matching before subdivision consists of the edges dual to all spokes at $a_i$, on **both** sides, since each region contains exactly one of these. Choose the global color swap so that the two unmatched sides on each center triangle give
$$
 0\le c_i\le a_i\le 1,\qquad 0\le c_{i-1}\le a_i\le1,
$$
where letters now denote heights rooted at $O=0$ and indices are cyclic. Indeed on each triangle the two nonreference steps run from $O$ through the relevant $c$ to $a$ and the reference edge closes it. Adjacent triangles traverse the common geometric edge oppositely and have opposite primal colors, giving consistent inequalities in (3).

Every such assignment extends with all $B_j=0$. On each outside triangle or quadrilateral the nonreference steps then proceed from the destination of the $a$ spoke, along a possible path edge of zero difference, to the $c$ spoke, then to $a$. Every step is zero or one and the reference edge returns to zero. All primal edges are allowed. For completeness, each ring variable assignment can put a unit difference on a nonreference ring edge or a $c$ spoke, by taking all $a$ equal to one and the appropriate $c$ equal to zero or one. All $a$ spokes can also become unused. For a path edge, set all ring values to one and the $B_j$ to a zero-one step along the path. Take its direction so that it increases on that nonreference step. The two regions using this edge require the same direction, since each region traces the edge in the direction from the $a$ destination to the $c$ destination, and at the two crossings of that path cut the ring vertices on the prefix side have the same type. Indeed the prefix accounts for $2j+1$ consecutive ring vertices for the cut after $B_j$. All other path steps vanish. This realizes the edge. The subdivision edges are covered since both statuses are possible on every subdivided edge.

At budget ten the only expensive faces are $O$ of length $6r$ and all $c_i$ of length twelve. The $a_i$ have length eight and the path faces length four. The labels are the full Boolean cube of $c$ values. The layer over each vector is connected by [H3](heights.md).

## Failure of every lower-dimensional test

If $c_{i-1}=0$, we can toggle $c_i$. Set the other $a$ values to one, $a_i=c_i$ and all $B$ values to zero. Flip the boundary of the union of $a_i,c_i$. These two faces share the length-five path and no further vertices off that path, by the region description. The boundary is a single cycle of length $8+12-2\cdot5=10$. Both endpoint assignments are feasible and differ by a unit on precisely those two faces, so it is alternating. Starting at any zero one can thus clear the ring in cyclic order. All vectors except all ones communicate.

At all ones every $a_i$ equals one. If just one $c_i$ changes, all $a_i$ stay one because of their other neighbor. The $Oc_i$ edge and both incident ring edges already cost $5+5+1=11$. If two or more $c$ values change, the corresponding $O$ spokes cost at least ten, with at least one further changed edge. Indeed otherwise all ring heights would shift together and the $Oa$ spokes would change too. Thus all ones is isolated in the label graph. At twelve all faces except the root are affordable, proving the threshold.

Omit one $c_i$ and the connected remainder already realizes the entire projection. Omit $O$ and all ones is identified with all zeros by relative heights. This proves the assertion for every proper subset.
