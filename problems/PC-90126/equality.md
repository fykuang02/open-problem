# The endpoint of the three-unit argument

This note extends the three-unit assertion in Section 3 of [the small-width proof](thin.md) to $q=4r>0$. Keep all the notation of that section, so $W=3(q+r)=15r$. We show that a balanced coloring cannot have a pair of oppositely directed essential cycles of class $\pm(p,q)$ for **each** of the three unordered color pairs. Thus the same double count gives $C_{111}\ge3C_{210}$.

## Equality in the row estimates

Suppose such a coloring exists. As before, each color pair has exactly two essential cycles. Each row has the following properties. Write $s$ for its vertical input word and $h$ for its horizontal input word. A horizontal run is a maximal cyclic interval on which $h$ is constant. It is good if throughout the run the vertical inputs equal the horizontal color of the preceding run, and bad otherwise. Let $B$ count bad runs, $m$ be the length of the cyclic run compression of $s$, and $T$ count compressed letters having two different neighbors.

The inequalities of Section 3 are
$$
6q\le m+T,\qquad m\le W,\qquad T\le 3B,\qquad B\le3r .
$$
At $q=4r$ their two extremes coincide. Hence
$$
m=W,\qquad B=3r,\qquad T=9r.
$$
There are no equal neighboring letters of $s$. Every good run has length one. Every bad run has length at least two and its two endpoints both count toward $T$. Also each bad run has a good run just before it, whose single letter counts toward $T$. Indeed these are necessary to attain $T=3B$, since each bad run can supply at most two letters and there is at most one additional letter from a preceding good run. In particular each bad run also has a good run just after it.

Each two-color projection of $s$ has exactly $2q$ cyclic changes, because each has at least $2q$ and the sum equals $6q$. For each color pair there are exactly $r$ arcs joining two bottom inputs. This follows since $B=3r$ distinct such arcs were exhibited in total and there can be at most $r$ per pair.

Delete from one projected word all the input letters of its bottom-to-bottom arcs. For each arc the two letters have opposite intersection signs on the same cycle. The signed counts of intersections of the two essential cycles with the lower cut therefore stay equal to $q$ and $-q$. Only $2(q+r)-2r=2q$ letters remain, so they all belong to these essential cycles. The remaining word is alternating. To see this, the two oppositely oriented cycles bound an annulus up to simultaneous reversal. Their intersections alone form a cyclically alternating sequence of signs along the cut. Any bottom-to-bottom arc on one of these cycles joins neighboring letters in the projection. Indeed a row arc has its internal vertices on the east-stay circle of the row. At any internal site along that arc a bottom input of the chosen pair would force the arc to end there. Equivalently, for the $3r$ exhibited arcs the inputs strictly between the two ends have the third color by construction. Consequently each deletion from the essential intersection list removes consecutive opposite signs and preserves alternation. An arc in a contractible cycle does not change this list.

Deleting letters cannot increase the number of cyclic changes. Since the initial and final projected words both have $2q$ changes, deleting any **one** exhibited arc first must preserve the count as well.

## Forced lengths

Consider a bad run with horizontal color $A$. Write $D$ for the horizontal color of the preceding good run and $C$ for the third color. The preceding good run has its sole vertical input equal to $A$ because it ends at a horizontal change to $A$. The vertical input immediately before this $A$ equals $D$ by the same rule. As this $A$ counts toward $T$, the first vertical input of the bad run is different from $D$. It is necessarily $C$.

Thus the arc forced by this bad run joins the adjacent input letters $A,C$, in that order. In the projection to $A,C$, let $x,y$ be the letters immediately before and after this adjacent pair. Deleting $A,C$ removes
$$
{\bf1}_{x\ne A}+1+{\bf1}_{C\ne y}-{\bf1}_{x\ne y}
$$
changes. The only case in which this is zero is $x=A$ and $y=C$. Since $s$ has no equal neighbors and only $D$ can be skipped in that projection, the six consecutive vertical inputs at this location must be
$$
 A,\ D,\ \underbrace{A,\ C}_{\text{arc}},\ D,\ C .
$$
The $D$ just before the arc has equal neighbors. It ends the run two runs before the bad run and therefore cannot end a bad run. Hence there are at least two good runs between successive bad runs. The bad run itself has length at least three. If it had length two, the last $C$ displayed would be the input of the next good run, which must instead be $A$.

We have proved $W\ge(3+1+1)B$, with equality since $W=15r$. Every bad run has length three and is followed by precisely two good runs of length one.

## A fixed quotient coloring

Take a length-five piece consisting of one bad run and the following two good runs. In the notation just used the horizontal and vertical inputs are
$$
 h=(A,A,A,C,A),\qquad s=(C,D,C,A,C).
$$
Indeed the last input of a horizontal run gives the next horizontal color and the input on a good run gives the preceding horizontal color. For the next piece $(A,D,C)$ becomes $(C,A,D)$. Take $(A,D,C)=(0,1,2)$ in the first piece by a global color relabeling. Up to a rotation the two input words and the vertical output word are repetitions of the following triples of length fifteen,
$$
\begin{aligned}
s&=212021012102010,\\
h&=000202221211101,\\
t&=210201021202101=L^8s .
\end{aligned}
$$
Here $L$ rotates one position to the left. The output follows at each site from the horizontal input, horizontal output and vertical input.

This rule persists from row to row without any freedom in the phase. In fact the indicator of counting toward $T$ in the vertical input word repeats $10101$ starting at a bad run. The second member of each adjacent pair of ones is precisely the start of a bad run. This locates the pieces from $s$ alone. In each piece the vertical letters determine $A,D,C$ and hence $h$. Thus the next row is the same colored row rotated by $L^8$. The minimal period of $s$ is fifteen, since the indicators force a multiple of five and the three displayed pieces are distinct. The closure condition gives $c+8d\equiv0\pmod {15}$.

The lifted coloring is invariant under $(15,0)$ and $(-8,1)$. The lattice generated by these vectors is also generated by $(15,0)$ and $(7,1)$, and it contains $(W,0)$ and $(c,d)$. Our coloring is therefore a lift of the displayed single row coloring of $H(15,7,1)$.

On this quotient encode a stay, east or north edge by $0,1,2$, respectively. The matching edge types at black sites $0,\ldots,14$ are
$$
\begin{aligned}
M_0&=112120200020121,\\
M_1&=020002012111212,\\
M_2&=201211121202000.
\end{aligned}
$$
To check the two-color cycles, regard each $M_i$ as the bijection sending a black index $l$ to $l,l+1$ or $l-7$ modulo fifteen according to its type. The cycles of $M_1^{-1}M_0$ and their classes are

| Black indices in order | Class in the basis $(15,0),(7,1)$ |
| --- | --- |
| $(0,8,7,14)$ | $(1,-2)$ |
| $(1,2,9)$ | $(0,0)$ |
| $(3,4,11,10)$ | $(-1,2)$ |
| $(5,12)$ | $(1,-2)$ |
| $(6,13)$ | $(-1,2)$ |

For a cycle with net east and north counts $e,b$ from $M_0$ minus $M_1$ on its black indices, the class is $((e-7b)/15,b)$. The table gives four distinct essential cycles. In any finite torus cover the preimage of each contains at least one essential cycle, since a lifted component projects with nonzero degree to that cycle. These four preimages are disjoint. This contradicts the assumed two essential cycles in the pair and proves the endpoint assertion.
