# The feasible east counts and a uniform interior margin

Consider the row graph in [the two-row construction](rows.md) with three positive color counts $b_i$ summing to $W$. Put $P_i=b_i/W$. To a row assign the vector of its east counts divided by $W$. The polygon of attainable averages is by definition the convex hull of the mean vectors of directed cycles of this finite graph. A periodic sequence of rows contributes such a vector. So does a vertically twisted one, by repeating the sequence with the corresponding rotations until the twist is removed.

## 1. Exact polygon

For $E$ in the plane $\sum_i E_i=1$ put $S_i=1-P_i-E_i$. The polygon is exactly
$$
        |S_i E_j-S_j E_i|\le P_k\qquad
        \text{for every permutation }(i,j,k)\text{ of }(1,2,3).
 \tag{G1}
$$
The variables are proportions, so on a cylinder closed after $d$ rows, the total numbers of east, stay and north edges of color $i$ are $Wd E_i,Wd S_i,Wd P_i$ respectively.

For necessity, contract the north edges on the torus. The union of matching $i$ with the reversed all-north matching, after removing doubled edges, gives oriented cycles with total displacement
$$
             Wd ( E_i,-S_i-E_i ).
$$
Indeed every non-north step of matching $i$ is followed by a reversed north step. The contracted vertex is visited by a color just when that color did not use the north edge there, and then exactly once. Thus the cycles for colors $i,j$ can meet only at contracted vertices where color $k$ used the north edge. They have no common noncontracted edge. In a little disk at each shared vertex, connect the two pairs of half-edges by chords, with at most one transverse intersection. The absolute algebraic intersection number is therefore at most $Wd P_k$. It is the absolute determinant of the two displacement vectors divided by the period area $Wd$, giving (G1). Periodic words can always be repeated first to avoid a small height. The argument equally applies to twisted words.

For sufficiency put $F_i=E_i/(1-P_i)$. In the plane $\sum(1-P_i)F_i=1$, the inequalities become
$$
 |F_j-F_i|\le v_k,\qquad v_k=\frac{P_k}{(1-P_i)(1-P_j)}.
$$
The numbers $v_i$ satisfy strict triangle inequalities, since multiplying $v_i+v_j-v_k$ by $\prod_l(1-P_l)$ gives $2P_i P_j$. The region is a bounded hexagon. In fact two equalities at a vertex must share their low end or their high end. Having one high end be the next low end would violate a triangle inequality. With common low end $i$ the vertex is
$$
 E_i=0,\qquad E_j=P_k/(1-P_i),\qquad E_k=P_j/(1-P_i).
 \tag{G2}
$$
These vectors satisfy the third strict inequality. The three vertices with common high end result from interchanging east and stay, or $F_l\mapsto1-F_l$ for every $l$.

To realize (G2), fix a set of $b_i$ columns and give color $i$ all north edges there and all stays elsewhere. The other $W-b_i$ columns have incoming north colors $j,k$ with the prescribed multiplicities. At such a column the arriving east edge has the opposite color to the incoming north edge among $j,k$. Through columns where $i$ is vertical, the horizontal color passes unchanged. Hence the outgoing north color at a column outside the set is the incoming north color at the next such column, cyclically. This constructs a periodic word. Over one full rotation of these letters each horizontal edge position sees color $j$ for a fraction $b_k/(W-b_i)$ of the rows. This is (G2). To exchange stays and east edges, map black sites $(x,y)$ to $(-x-y,y)$ and white sites to $(1-x-y,y)$. This fixes the north type and preserves width, with no twist after taking a height multiple of $W$ as well as the old period. Thus all six vertices occur.

For use with seam weights, the seam color of a row is the color on the east edge from the last column to column zero. The cycle average of its unit vector equals the above mean east vector. For each color, summing conservation at each column over a periodic set of rows makes the east totals at successive horizontal positions identical. Thus the same polygon applies to the seam statistic.

## 2. Interior points from balancing

Use the stay reference and period basis $(W,0),(c,d)$. A nonhorizontal line has primitive direction $(p,q)$ with $q>0$. Suppose a coloring on this line exists. If a color has winding $(a_i,b_i)$ then $Wd E_i=Wa_i+cb_i$. The total winding is $(d-c,W)$. Hence along the real line through the barycenter,
$$
 E_i=1/3+u(P_i-1/3),\qquad S_i=1/3-(1+u)(P_i-1/3),
 \qquad u=(c+Wp/q)/d .
 \tag{G3}
$$
Let $0,\ldots,H$ be the height indices from the first to the last attained height on this line among **individual** matchings, including any missing indices between them. Then $H\le W/q$. Say that a triple of indices is interior if all are strictly between $0$ and $H$.

Consider a source coloring and two colors with indices differing by at least two. Decrease the larger by one and increase the smaller by one to obtain a target triple, assumed interior. In this section $P,E,S,b$ will refer to that target. Write $\delta$ for the smallest of the nine entries of $P,E,S$. We claim that the target $E$ has distance at least $q\delta/(8W)$ from the boundary of (G1) in the plane of fixed sum.

First, $P_i,E_i,S_i$ are affine functions of the index with nonnegative endpoint values. Each takes value $1/3$ at the mean of the three indices. The maximum endpoint value is at least $1/3$, and the target indices are integral and strictly interior. Consequently
$$
              P_i,E_i,S_i\ \ge\ 1/(3H)\ \ge\ q/(3W).
 \tag{G4}
$$
Under (G3) each slack of (G1) is one of the linear forms in $P$
$$
             P_k\pm t(P_i-P_j),\qquad t=|1+2u|/3 .
$$
At the source, including a source with some zero counts, these slacks are nonnegative by the intersection argument. The same holds at the source with the two colors exchanged. The target is a convex combination of the two. More precisely if the gap in indices is $g\ge2$, the exchanged source gets weight $1/g$ and the two changed entries of the source differ by $gq/W$. A linear slack with coefficient vector a permutation of $(1,t,-t)$ is therefore at least
$$
               \frac qW\min(2t,|1-t|,1+t).
$$
This suffices unless $t$ is close to zero or one.

If $t<\delta/4$, the definition of $\delta$ gives slack at least $3\delta/4$. If $|1-t|<\delta/4$, replace $t$ first by one. The resulting slacks are $1-2P_i$ for various $i$. One of the vectors $E,S$ is within $|t-1|$ in each coordinate of $(1-2P_i)_i$, by (G3) and $|P_i-1/3|\le 2/3$. Thus restoring $t$ leaves slack at least $\delta/2$. Outside the two neighborhoods the previous lower bound gives at least $q\delta/(4W)$. Finally at fixed $P$ the linear parts of the constraints as functions of $E$ have Euclidean norm at most two, since $S_i E_j-S_j E_i=(1-P_i)E_j-(1-P_j)E_i$. This proves the distance assertion.
