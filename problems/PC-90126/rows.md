# Two rows of the honeycomb transfer

## Conventions and statements

We use the row convention of [Qian, Section 3](https://github.com/QingyunQian/OpenProblemHunter/blob/3f8e718d0950c20c148041a69d29e29119cb1aed/problems/PC-090126-torus-dimer-winding/proof.md) and [Zhang and Cui, Section 2](https://github.com/DelicateNorman/pc-90126/blob/96dd7589662902af4125241aeffd99d2a529765f/proof.md). Take a horizontal circle of $W$ columns, with indices in $\mathbb Z/W$. In one row the white vertex $W_l$ has an incoming north edge of color $s_l$, an incoming east edge of color $h_{l-1}$ and a stay edge of color $f_l$. The black vertex $B_l$ has that stay edge, an east edge of color $h_l$ going to $W_{l+1}$ and a north edge of color $t_l$ going out. At each vertex all three colors occur exactly once. This specifies a transition from $s$ to $t$. The numbers $b_i,b_j,b_k$ of occurrences of colors $i,j,k$ agree in the two words, by counting occurrences at black and white vertices separately. Write $(Ls)_l=s_{l+1}$.

Assume $b_i,b_j,b_k>0$, and consider the directed graph of these transitions on all words of this content. Parallel transitions are allowed. In a strip of consecutive rows, retain just colors $i,j$ and cut at its lower and upper boundaries. Paths and cycles result. A through arc is a path joining a lower boundary end to an upper one. A cap joins two lower ends and a cup joins two upper ends.

1. For any two neighboring positions of different colors in $s$, a two-row strip realizes $s\to Ls$ or $s\to Ls^{\rm ex}$, where $s^{\rm ex}$ exchanges the two letters. With $i,j$ the exchanged colors, this strip has one lower cap at these positions, one upper cup at the shifted positions, and all other $i,j$ ends go through to their shifted copies. In particular the transition graph is primitive.
2. For any choice of two distinct colors $i,j$ there is a strip of $2\min(b_i,b_j)$ rows with exactly $|b_i-b_j|$ through arcs of these colors, the smallest possible number. From any prescribed starting word such a strip can also be reached after at most $W(W-1)$ additional rows. Adding rows to either end cannot increase the number of through arcs.

## A reverse row

Given a transition $(s,h,f,t)$, the next row can take
$$
s'_l=t_l,\qquad f'_l=h_l,\qquad h'_l=f_{l+1},\qquad t'_l=s_{l+1}.
$$
The three colors at its $W_l$ are precisely those at the first row's $B_l$, and those at its $B_l$ are the ones at the first row's $W_{l+1}$. Thus the output is $Ls$. The correspondence of vertices exchanges the ends of the strip, mapping bottom position $l$ to top position $l-1$, and fixing the position on the intermediate boundary. The east and stay edges are interchanged. In particular the combined number of east edges of color $u$ in the two rows is $W-b_u$ for each color $u$.

## One prescribed cap

Use a cyclic relabeling of the columns. In the input word let position $0$ be the last $k$ before the chosen neighboring letters $i,j$ in either order. Let $1,\ldots,m$ be the nonempty intervening run of letters different from $k$, ending just before the next $k$. The chosen positions are $a,a+1$ with $1\le a<m$. The next $k$ can be the same site $0$ after a full turn.

First prescribe the edges of color $k$. Its incoming north edges are given by $s$. Use the east edges from $B_0,\ldots,B_{a-1}$, the outgoing north edge at $B_a$, and the outgoing north edge at every other site with incoming $k$ apart from $0$. Put $k$ on the stay edge wherever the black vertex is still unused. This is a matching of the row including its prescribed boundary ends. Indeed $W_1,\ldots,W_a$ receive $k$ from the east edges, the white sites with incoming $k$ are already covered, and every remaining white site receives $k$ on its stay edge.

Delete these $k$ edges. In what remains the following paths describe the whole row.

* The two inputs at $W_a,W_{a+1}$ meet via the stay edge at $a$ and the east edge from $B_a$. This is the cap.
* Each input at $W_r$, $1\le r<a$, goes straight to the output at $B_r$ by the stay edge. Each non-$k$ input outside $1,\ldots,a+1$ follows the incoming east edge back to $B_{r-1}$. If that black site has no outgoing boundary end in the deleted graph, it is one of the sites of stationary $k$ north edges. Continue backwards by its stay edge and the previous east edge until the first non-$k$ site is reached. This gives an output. Such a run of stationary sites ends before reaching $0$ because $a+1$ is non-$k$.
* The output at $B_0$ goes by its stay edge to $W_0$, then backwards by the previous east edge, continuing through any stationary $k$ sites just as above. It reaches the output at the last non-$k$ site before $0$. This is the cup. Its second end may be $B_{a+1}$.

These paths exhaust the sites. In particular the same description applies to a single $k$ and to a block of consecutive $k$ sites crossing the indexing seam. Color each path alternately with $i,j$. At the cap the two boundary colors must differ, as prescribed, and each through arc ends with the color with which it started. The cup can take either of its two orders. All these assertions also follow from bipartiteness, since ends on the same side of the strip are incident to vertices of the same bipartition class.

Use the reverse row just constructed. Its cap closes the first cup into a cycle, its through arcs return to the original boundary positions shifted by $-1$, and its cup joins the shifted positions $a-1,a$. Interchanging colors on that last cup alone, including the two output edges, exchanges the corresponding letters and does not affect the join between rows. This proves the two alternatives. The edge counts of the reverse pair stated above refer to the choice without this final interchange.

## Primitivity and the minimum number of through arcs

Every current word has two different adjacent letters. The construction allows a step of two rows to do nothing or to exchange any prescribed unequal neighboring letters, with one overall left rotation in either case. In the frame rotating with these steps, ordinary adjacent exchanges reorder any word into any other with the same content in at most $N=W(W-1)/2$ exchanges. For example, label equal letters in their order of appearance and sort into the prescribed order preserving these labels within each color. For any $n\ge N$, use the target $L^{-n}t$ in this rotating frame, and pad with idle steps to length $n$. This realizes any $s\to t$ in $2n$ rows. Each $s$ has an outgoing row, so the same is true in $2n+1$ rows. This proves primitivity even with all closing twists left unspecified.

At either boundary of a strip, each same-side pair uses one $i$ and one $j$. Hence there are at least $|b_i-b_j|$ through arcs. For equality choose a starting word beginning with $\min(b_i,b_j)$ consecutive disjoint pairs $ij$, followed by the remaining letters in any order. Process one pair per two rows in the rotating frame, using the alternative without interchange each time. A block for a new pair passes all other $i,j$ positions straight to their shifted copies, so previously created cups stay cups and every new pair removes exactly two through arcs. After the indicated number of rows there remain just $|b_i-b_j|$ through arcs. Primitivity gives the claimed entrance length from any prescribed word.

Every through arc of a longer strip uses at least one through arc of each substrip, and different paths use disjoint arcs. On closing vertically, even with a twist, a simple two-color cycle with signed vertical winding $q$ must use at least $|q|$ through arcs of the substrip. Indeed its signed crossings of a horizontal boundary sum to $q$, and every same-side excursion contributes zero to that sum. Orient $i$ edges black to white and $j$ edges white to black. The vertical winding summed over these cycles is $b_i-b_j$. Thus a closed coloring containing a minimum strip cannot have cycles of strictly opposite vertical windings in these colors.
