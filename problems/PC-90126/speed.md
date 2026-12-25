# Decreasing the number of through arcs

This proves the suppression estimate (T7) using the tilted row probabilities of [the transfer argument](transfer.md) and the reverse row and neighboring exchanges of [the two-row construction](rows.md). Fix two colors $A,B$, and call the third $C$. All three north counts are positive. Write $L$ for left rotation. In a strip with a prescribed input word retain the edges of colors $A,B$. At either boundary an active end is a north edge of color $A$ or $B$. Let $R_t$ be the number of through arcs in the first $t$ rows. By convention $R_0=b_A+b_B$. Put
$$
 D=|b_A-b_B|,\qquad J=\frac{W^2}q\log(2W/q),\qquad M=\lfloor W/q\rfloor.
$$
Here $J$ is the quantity called $B$ in (T1). Then $D\le R_t\le W$, and $R_t$ never increases. Let $\mathcal O$ be the event, after closing the strip with the prescribed twist, of two cycles of these colors with opposite **vertical windings $q,-q$**. Orient $A$ forward and $B$ backward. For $d\ge\exp(C_0 MJ)$ with a sufficiently large absolute constant $C_0$, we prove
$$
 \Pr_s(\mathcal O\mid\mathcal E_s)
                  \le \exp\{-d\exp(-C MJ)\}.                        \tag{T7}
$$
Here $\mathcal E_s$ fixes the twisted endpoint and the required seam counts for initial word $s$, as in (T6). Constants in bounds do not depend on $s$. The point is that a prescribed extension need only decrease the count once. The next decrease can be sought from the new configuration, even after intervening unsuccessful extensions.

## 1. The number of color changes

Write $V_t$ for the number of cyclic color changes in the sequence of **through** ends at the top, zero for an empty sequence. It never increases. In fact these ends correspond in cyclic order and with unchanged colors to a subset of bottom ends. With further rows the subset can only shrink. The order assertion follows from disjointness in the cylinder, or by cutting it along one through arc. Hence
$$
       Z_t=(R_t-D)\mathbf 1_{\{V_t\ge2q\}}
$$
is nonincreasing.

On $\mathcal O$, we have $Z_d\ge1$. First, each closed two-color cycle has absolute vertical winding at most its number of through arcs, because its same-side arcs have opposite signs at their endpoints. The two opposite windings force $R_d>D$ by strict triangle inequality in the sum over cycles. Second, the two chosen disjoint essential curves with their orientations bound an annulus up to simultaneous reversal. Their intersections with the top cut, read along the cut, alternate in sign as one enters and leaves the annulus. The signs are just the two colors up to an overall convention. Remove the intersections at ends of top cups. Each such cup belongs to a single cycle, with opposite signs at its two ends, and bounds a disk with a segment of the top circle away from the lower boundary. Within this disk the other top ends are themselves paired by cups. Delete from inside out, skipping cups of other cycles since their ends are absent from the list. Each deletion thus removes consecutive opposite signs from the cyclic list and preserves alternation and both signed totals. At least $2q$ listed through ends remain. They form an alternating subsequence, proving $V_d\ge2q$.

## 2. Joining neighboring active ends

Consider two consecutive active letters in cyclic order on a row, of different colors. Relabel the two colors so that the letters in that order are $A,B$. Assume some occurrence of $C$ lies **outside** the gap between them. There are two rows taking the word $w$ to $Lw$ in which the chosen ends form a lower cap and their shifted copies an upper cup. Every other active end goes through to its shifted copy.

To construct the first row, read the input cyclically starting at $A$. Up to and including the first nonempty run of $C$ after $B$ it has the form
$$
                  A C^r B x_1\cdots x_m C^l ,
        \qquad r,m\ge0,\quad l\ge1,\quad x_j\in\{A,B\}.
$$
Start the horizontal color at $C$. At the first letter change it to $A$, then keep it across $C^r$. The bottom $A$ arc goes through its stay edge and along the horizontal edges to the bottom $B$ arc. At each site of $B x_1\cdots x_m$ both entering colors are active and distinct. Choose the outgoing horizontal color opposite to the next active letter, choosing either active color at the final site of this stretch. The vertical output is the other active color. At the following $C^l$ keep the horizontal color until the last $C$, where it changes back to $C$.

Indeed inside $B x_1\cdots x_m$ the stays have color $C$. Thus each bottom $x_j$ connects to the top end of the preceding site, and the top end at the last active site connects to the top end at the last $C$ in $C^l$. This creates just one cup. For the rest of the word, partition the sites into blocks $x C^a$ with $x$ active. Enter and leave each block horizontally in color $C$. If $a=0$, retain both input colors in their directions. If $a>0$, change the horizontal to $x$ at the active letter, keep it up to the final $C$ and there change back to $C$. The bottom active port goes through to the final site of the block.

This first row has one cap, one cup and all other active ends going through. Its reverse row closes that cup into a cycle and sends all other through arcs back to their shifted copies, producing the stated two-row operation. The construction allows arbitrary numbers of $C$ letters between active ends subject to the one stated outside-gap condition.

## 3. A short extension after switching some cups

Fix a prefix of $t$ rows with $Z_t>0$. Through arcs have the same color at their two ends by bipartiteness, and a cup has different colors at its ends. There are at least $2q$ intervals between consecutive top through ends of opposite colors. If all letters $C$ occur in one gap between consecutive active letters, exclude the interval containing that gap if present. At least $2q-1\ge q$ intervals remain. These have disjoint interiors, and the sum of their lengths in column steps is at most $W$. Choose one of length at most $M$ and call it $I$. For any two consecutive active positions in $I$, including its endpoints, there is a $C$ outside their gap. This condition will be preserved as the word rotates.

All active ends strictly inside $I$ are paired there by cups. In fact an embedded arc in the cylinder from its top boundary to itself cuts off a disk on the side away from the lower boundary. The boundary segment of this disk cannot contain a through end, by disjointness. Thus the cups in the interval form a noncrossing pairing. The maximal cup intervals under inclusion have disjoint spans and cover every interior active end. For the empty prefix there are no cups and the same statements hold.

Name the starting through color of $I$ red and the final one blue, choosing those names among $A,B$. For each maximal cup interval, interchange its two colors along the entire cup, including the top boundary edges, if needed to make the first end blue and the other red. These switches produce a valid colored prefix. Each switch only interchanges two colors at any visited vertex. The initial word, the two-color geometry, through colors and $Z_t$ remain unchanged. On the top word only the two endpoint letters are exchanged.

Apply the two-row operation of Section 2 to the red through end and the blue first end of the first maximal cup. In the resulting longer strip, the through end has moved to the red far end of that cup in the rotating frame. The new upper cup remains behind it. All interior nested cups remain cups. Continue with the next maximal interval, always using consecutive active letters in the rotating frame. After the last such interval, join the red through end to the final blue through end. This reduces the number of through arcs by two. There are at most $M$ operations, each of length two. If $w$ was the original top word and $\tilde w$ the word after the switches, the final word is
$$
                         v=L^k\tilde w,\qquad k\le M .
$$

There is a directed path of length at most $4M$ from $v$ to a rotation of $w$. Indeed the exchanges between $w$ and $\tilde w$ are at the ends of disjoint spans in one cyclic interval of length at most $M$. An exchange at distance $a$ costs at most $2a-1$ neighboring exchanges, by moving the first letter across and returning the other one. Thus $2M$ such exchanges suffice. Implement them from $v$ in the rotating frame by the neighboring two-row construction, skipping exchanges of identical letters. For exchanges involving color $C$ use the same neighboring construction with a different pair of colors. The return path is only used to compare eigenvector entries.

## 4. Comparison of prefix probabilities

First work without conditioning on the final endpoint or counts. It is useful to express the same probabilities using a rotationally invariant weight. Write $X_e$ for the vector of counts of all east edges in row $e$ divided by $W$. Put $m_i(w)=W^{-1}\sum_{j:w_j=i}j$. The seam identity in [the transfer argument](transfer.md) gives $X_e-Y_e=m(v)-m(u)$ for a row from $u$ to $v$. Therefore $\hat g(u)=g(u)\exp(-\theta\cdot m(u))$ is the positive right eigenvector with the same root for the weights using $X$. Rotation preserves those weights, so $\hat g$ is invariant by uniqueness and the finite order of rotation. The probability of a path of length $l$ from $s$ to $w$ is exactly
$$
    \exp\{\theta\cdot X(\mathrm{path})-l\log\rho\}\,\hat g(w)/\hat g(s),
$$
with $\|\theta\|+|\log\rho|\le C J$ by (T4). Applying the upper bound one to the probability of the short return path to a rotation of $w$ gives
$$
                        \hat g(v)/\hat g(w)\ge \exp(-C MJ).
$$

A cup switch changes each seam count by at most two, uniformly in the height of the prefix. Orient its edges of color $A$ from black to white and those of color $B$ oppositely. This gives a consistent orientation along the arc. The change in the count of $A$ is up to sign its signed number of crossings of the horizontal period seam, since every crossing of an east edge in its black-to-white direction has the same sign. The change for $B$ is the opposite. Close the arc by a segment of the top boundary, moving the segment just outside the strip if necessary. This adds at most one seam crossing. The resulting simple closed curve on the cylinder has horizontal winding zero or $\pm1$, proving the bound.

The switch of two boundary letters also changes each component of $m$ by at most one, so the change of $X$ per cup is bounded by a constant. At most $M$ cups are switched and at most $2M$ rows appended. Consequently the total change in $X$ is $O(M)$ in absolute sum. Choose one definite modification and extension for each prefix with $Z_t>0$. Its resulting prefix, of length $t+2k$, has probability at least $\exp(-C MJ)$ times the original prefix probability by the preceding estimates. This comparison uses the ratio of endpoint eigenvectors only once.

A path of length $t+2M$ can extend the selected modifications of at most $2^W$ original prefixes. Indeed its first $t$ rows reveal the two-color geometry of the original prefix and all unchanged edges. The original can differ only by switches of a subset of its top cups, of which there are at most $W$. The prescribed choice of operation then determines $k$ and the required extra rows. This handles different lengths of the selected extensions. Each continuation of any such prefix has $Z_t-Z_{t+2M}\ge2$ because the initial modification preserved $Z_t$, $R_t-D$ was initially at least two and further rows cannot increase either count.

Sum the comparisons over the original prefixes and use the multiplicity bound. With expectation for the original tilted chain started at $s$, this yields
$$
 \mathbb E_s(Z_t-Z_{t+2M})
       \ge \exp(-C MJ)\Pr_s(Z_t>0)
       \ge \exp(-C' MJ)\mathbb E_s(Z_t).
$$
The first inequality absorbs the overlap factor using $MJ\ge W\log 2$. The second uses $0\le Z_t\le W$. This argument compares whole prefix events. It does not assert that every fixed previously colored prefix admits the selected extension without recoloring.

Iteration and monotonicity imply
$$
       \Pr_s(Z_d>0)
          \le W\exp\{-\lfloor d/(2M)\rfloor\exp(-C MJ)\}.
$$
Use the lower bound (T6) on $\Pr_s(\mathcal E_s)$ to condition. The resulting logarithmic loss $e^{C W}\log(d+1)$, and the factors $W$ and $2M$, can be absorbed in the exponent in (T7) by increasing the absolute constant in the height threshold. Indeed $MJ\ge W\log 2$ and $d/\log(d+1)$ increases. By Section 1 the resulting probability bound implies (T7). Conditional on $\mathcal E_s$ all colored paths have equal probability, and this estimate holds for every initial word, so it holds for the entire twisted count.
