# An interaction-independent bound from clusters of disagreement curves

We use the common-record purification convention, the nuclear norm between the two copies and the fixed-sector seam of [lines.md](lines.md). We prove, for every fixed real $U$,
$$
  \gamma>20J \quad\Longrightarrow\quad
 \limsup_{L\to\infty}\frac{\tau_P(L;U,\gamma)}{\log L}
       \le \frac1{\gamma-20J}.                                      \tag{U1}
$$
Only sufficiently large even $L$ matter. The small enumerations below can be used as written for $L\ge16$. The estimate uses an explicit conservative constant. There is no proposed physical transition at that value.

The proof uses the common-record two-copy method of [Titov #320](https://github.com/OpenRSI-Foundation/physics-commons/issues/320) and [Zhang and Cui #1439](https://github.com/OpenRSI-Foundation/physics-commons/issues/1439), and the occupation disagreement construction of [Qian and Yu #4228](https://github.com/OpenRSI-Foundation/physics-commons/issues/4228) for a different free model. The extra issue is how to retain *all* diagonal interactions in the propagators while using the system swap, which is needed for entropy. For this purpose the active curves need to be grouped into clusters.

## 1. A swap on each spanning cluster

Work within one fixed particle-number sector. Replace the seam by its fixed sign on the full spin system *before* expanding, exactly as in the entropy argument of [lines.md](lines.md). Denote by $u_b=v_b\otimes v_b$ the doubled unnormalized output ket for a common measurement record $b$ and by $F$ the swap of the two systems, excluding their references. Use the projective tensor norm $N$ between the two copies, each including its reference. In particular $N(u_b)=\|v_b\|^2=p_b$.

Expand the two ket evolutions in hopping marks, one copy and one bond per mark, keeping diagonal evolution exact. At the bottom resolve the system occupations separately in each copy. The full expansion is absolutely convergent at fixed $L,t$ and fixed finite measurement schedule, by the finite-dimensional Dyson series with a bounded hopping generator and finitely many bottom labels. The total number of marks may be arbitrary. With respect to the integrated times, simultaneous marks, or a mark coincident with a measurement, have measure zero.

An active segment is a maximal vertical stretch where the two occupations disagree. A nonzero hop switches the active status at both endpoints, as it reverses two distinct occupations in one copy. Join the two incident active half-edges at each mark. This gives disjoint curves in the graph of active legs. Curves may be closed or have their two endpoints on the bottom or top time boundaries. A zero-mark vertical curve is permitted. The horizontal coordinate is a site of the periodic chain. Absolute times lie between $0$ and $t$.

Two curves are in contact when active vertical segments on neighboring sites overlap over positive time. A cluster is a connected component under this contact relation. Call it spanning when it touches both time boundaries. A spanning cluster need not contain an individual curve from bottom to top. The sum of lengths of its vertical pieces is at least $t$. Indeed the union of their time projections, including endpoints, is a connected interval containing $0,t$. No two of its segments on the same site have overlapping interiors.

Consider any cluster not touching the bottom. Interchange the two occupations on its active vertical pieces, leaving everything else unchanged. At a hop of this cluster the copy performing the hop is exchanged. The other two incident half-edges are inactive and have equal bits in the two copies, so the result is an allowed history of equal hop weight. Every diagonal term on one site or one nearest-neighbor pair has the same sum in the two copies. If both endpoints disagree they are in the same cluster, and if only one disagrees the other is common to both copies. This uses the interaction range. The bottom labels, references, common record and active geometry are unchanged. We thus have an involution on the full occupation histories. It exchanges the top occupations of the chosen cluster.

Consequently, after summing the histories, the action of $F$ can be replaced on each history by that of just the top swaps $F_C$ of its spanning clusters. Indeed first apply the involution to all top-touching clusters disjoint from the bottom, as a change of summation variables. The remaining equal bits at the top already agree under the swap. For each history use
$$
 I-\prod_{C\ {\rm spanning}} F_C
 =\sum_{\varnothing\ne\mathcal S\subseteq\{C\ {\rm spanning}\}}
    (-1)^{|\mathcal S|-1}\prod_{C\in\mathcal S}(I-F_C).             \tag{U2}
$$
At the top a swap on any specified set of mismatching sites equals the product of the bit flips on these sites in both copies. This identity holds on the entire mismatch subspace regardless of the signs. Each factor $I-F_C$ therefore costs at most two in $N$ on the histories selecting that cluster. Counting selected subsets before estimating is essential, since other spanning clusters must remain unrestricted.

## 2. Resum the outside, including all the diagonal evolution

Specify the geometric histories of the selected clusters, with their marks, and any specified signs as below. These histories have disjoint active interiors on a given site. Different selected clusters never have simultaneous active neighbors, though their shells may intersect. At a time between prescribed marks let $D$ be the sites active in the selected clusters. Let $S$ be the external neighbors of $D$, excluding $D$ itself. The following conditions specify exactly the selected clusters, allowing arbitrary additional clusters.

* On $D$ there must be a mismatch, with the required sign whenever a sign has been specified.
* On $S$ the two bits must agree. Impose this pinch upon entry into $S$, including at the bottom if necessary.
* Until the next prescribed mark, forbid all additional hopping marks meeting $D\cup S$. Measurements cannot occur on $D$. No measurement prohibition is imposed on $S$.
* At a prescribed mark impose the selected incident legs and use the hopping at that bond. The two opposite legs at that mark are forced inactive, since each incident bit switches. Update the shell after the mark.

These rules are necessary. A mismatching shell site would belong to the selected cluster, and a hop touching an unchanged shell would toggle mismatch on that shell. They are sufficient by expanding the remaining propagators back into hops. Every active segment joined at a marked leg has already been included, and every other positive-time contact has been excluded. A shell shared by several segments needs only the same equality constraint. Costs of an arbitrary number of pinches here do not multiply the estimate.

On an interval of fixed $D,S$ the remaining propagation is precisely the product of the unitary evolutions of the two copies with all diagonal terms present and hops restricted to sites outside $D\cup S$. It preserves $N$ and the constraints. It is valid even with coherently unspecified signs on $D$ or equal bits on $S$. There is no need to resolve diagonal phases as a power series or to replace them by their absolute value termwise. Measurements away from $D$ have total cost at most one after summing the common results. These assertions follow on simple tensors by Cauchy-Schwarz and then on general tensors by the nuclear norm decomposition. The projections on matched or mismatched pairs of bits at one site are contractions too. For the second case the two retained blocks are the off-diagonal blocks of the two-copy coefficient matrix, obtained from a matching pinch by exchanging the two columns in that local bit before and after it. Fixing just one sign is a product projection.

This reconstructs exactly the sum in (U2) for the specified selected geometry. In particular we may estimate *after* resumming all omitted events. Different marks are integrated once in their chronological slots. For several paths the interleavings partition the time domains into disjoint simplices up to null sets. This introduces no factorial per curve. Unordered sets of distinct curves or clusters are counted as unordered sets. The finite-schedule manipulations are justified before the bounds by absolute convergence, since (U2) involves at most $L$ spanning clusters and $N$ is a norm in finite dimension.

## 3. Mark weights, including a sign saving

Orient each vertical segment upward for a positive mismatch (first bit minus second) and downward for a negative one. A move preserves its sign. A creation or annihilation has two opposite signs. Hence this rule orients each entire signed curve. In path order, an upward-to-downward turn is a chronological annihilation and a downward-to-upward turn is a creation. A choice of the orientation and the ordered mark times determines the signs. Thus we count signed curves in their directed order with no additional initial sign multiplier.

For specified signs the move, creation and annihilation cost respectively $J,J,2J$. For a move, pinch the entering site into the two possible matching bits. For each entering bit exactly one copy can hop. For a creation, pinch into the matching pair configurations $01,10$ before the hop. With the specified outgoing signs only one copy can hop in each of these blocks. For an annihilation both copies can hop on the incoming fixed bits, so use the sum of their costs. These are the estimates of [lines.md](lines.md) with the seam sign fixed and hold with arbitrary other sites and references.

A finite boundary arc with both endpoints on the same boundary has an odd number $m$ of time turns. The factors beyond $J^k$ for the bottom and reflected top arcs are respectively $2^{(m+1)/2}$ and $2^{(m-1)/2}$. Their sum is $3\cdot 2^{(m-1)/2}$. For the special case $m=1$, the sum can be reduced from three to two as follows.

On a bottom-to-bottom arc with a single turn, leave the mismatch signs unspecified. A move on a mismatched and a matched site costs $J$ simultaneously for either sign. In fact on these subspaces the total hop of the two copies is a common scalar of modulus $J$ times the site exchange in both copies. This identity follows on all four basis choices since just one of the two copies has unequal bits across the bond. At the annihilation, use both hopping operators, for cost $2J$ on the entire mismatch subspace. Nonzero terms necessarily have opposite incident signs. Thus the two orientations together cost $2J^k$ instead of $4J^k$. This is an estimate on the resummed expression with the sign constraints removed, not a cancellation of upper bounds taken earlier. The support constraints, diagonal evolutions, top swaps and all other selected curves are independent of these signs. It can therefore be used simultaneously on every such arc. To keep the directed enumeration, distribute its cost equally between the two orientations. Each geometric arc occurs in both directions with equal geometric weight in the estimates. Alternatively, count each such unsigned arc once, for instance by ordering its two distinct bottom endpoints, and use the two-to-one symmetry to evaluate the sum. In the latter interpretation, the geometrical attachment points are marked independently of the orientation. In either case the combined factor after adding the reflected top case is
$$
       g(m)=
       \begin{cases}2&m=1,\\3\cdot 2^{(m-1)/2}&m\ge3\text{ odd}.\end{cases}
                                                                    \tag{U3}
$$
Here the top case alone still costs one per directed orientation.

Conditional on the prescribed mark times, the empty selected segments have probability $\exp(-\gamma\sum \ell)$ under the independent Poisson clocks. This is charged *before* dropping incompatibilities. The bound on the remaining common outcome sum holds uniformly on that event. For an unordered family of $r$ spanning clusters reserve $e^{-art}$, where $a>0$, from this weight. Their total active length is at least $rt$. All estimates below use rate $\gamma-a$ on each vertical length. The remaining interaction never enters the weights.

## 4. The tree estimate

We now work in units $J=1$, by rescaling all times by $J$ and rates by $1/J$. Write $G=\gamma/J$ and rescale $a$ likewise. Each marked time differential cancels one factor $J$. Put
$$
   u=v=1/2,\qquad \beta=G-a-u,\qquad z=e^{v/2},\qquad r=\sqrt 2 .
$$
For (U1) fix any $0<a<G-20$, so $\beta\ge 19.5$. In bounds increasing as $\beta$ decreases one may always use $\beta=19.5$.

For each curve, every vertical segment has two possible *sides*, the left and right neighbor. Discard a side if the corresponding neighbor is already occupied by the same curve throughout the interval, up to null times. That side cannot support positive-length contact with any different curve in an admissible family. Let $s$ be the number of sides left and $l$ the total vertical length of this curve. A curve with $k$ marks has $k+1$ segments if it has time-boundary endpoints and $k$ if it is closed. In particular $s$ is at most twice the number of segments.

A cluster may be overcounted by choosing a root curve that touches the bottom and a spanning tree of contacts between its curves. Select a contacting pair of segments on each tree edge. This is possible since the contact graph is connected. Construct trees away from the root. For a given parent segment of length $\ell$ and one of its remaining sides, we will prove that the total integrated cost of attaching **one** child, with descendants, is at most
$$
                         (u\ell+v)/2 .                              \tag{U4}
$$
The child's designated segment must be on the indicated neighboring site, overlap the parent in time, and have its corresponding side free for contact. In the estimates other inter-curve exclusions may be dropped. Keep any needed constraints *within* the child. We estimate by recursion in the number of generations. Given (U4) at lower depth, the sum over unordered collections of children with subtrees attached to this child is at most
$$
 \exp\left(\frac12\sum_{\text{remaining sides}}(u\ell_i+v)\right)
       \le e^{ul}z^s.                                                \tag{U5}
$$
For every fixed child count $j$ one can first order the children, dividing by $j!$ before dropping exclusions. Geometries repeated only after relaxing constraints are harmless. Without relaxation every curve has a distinct set of marked legs or is a distinct zero-mark vertical, so the factor is legitimate. The induction begins with no descendants. It suffices to verify (U4) with the single child's bare weight multiplied by (U5). This replaces its vertical rate by $\beta$ and adds the factor $z^s$. Finite-depth monotone limits then cover all finite trees.

For convenience we bound the sum over the **two** possible sides of a given parent segment by $u\ell+v$, even if the actual parent has fewer sides available. The relaxed single-child sum has equal costs on the two sides by spatial reflection, with the parent site and time interval fixed. Thus its half works for any one remaining side. A specified side of a child's designated segment, facing a parent, fixes the horizontal translation of the entire step word. All child counts below already include both possible parent sides.

## 5. Children with both ends on the same time boundary

Parametrize a directed arc by $k\ge1$ spatial steps and $k$ distinct times. For a bottom arc the endpoint times are both zero. Top arcs can be reflected in time for counting, with the combined factor (U3). For an upper bound simply ignore the overlap in time with the parent. At most $s$ choices designate the child's attaching segment and side. Thus the weight includes the factor $s z^s$. Reflection in time leaves $s$ unchanged.

Here are exact finite upper sums for short arcs, with the time upper bound extended to infinity. For a permutation of the marks' chronological ranks along the arc let
$$
    t_0=0,\quad (t_1,\ldots,t_k)\in\mathfrak S_k,\quad t_{k+1}=0.
$$
The rank intervals between $j$ and $j+1$, $0\le j<k$, have independent integration variables equal to their positive *time gaps*. For a segment $i$ let $H_i$ be the set of the rank intervals between $t_i,t_{i+1}$ and put $a_j=\#\{i:j\in H_i\}$. Every $a_j$ is positive. The time integral over these gaps of the weight $e^{-\beta l}$ is
$$
                      \frac{\beta^{-k}}{\prod_j a_j}.
$$
Let $x_i$ be the sites visited by the spatial walk, with $x_0=0$ for now. Discard a word whenever two sets $H_i$ on the same site intersect. Otherwise compute
$$
 s=\#\{(i,d):d\in\{-1,1\},\
               H_i\setminus \bigcup_{x_b=x_i+d} H_b\ne\varnothing\}.
$$
There are no wrap ambiguities for these short walks when $L\ge16$. The polynomial $P_k$ adds $g(m)s z^s/\prod a_j$ over the retained permutations and step words. Here $m$ is the number of local extrema of the rank word, omitting its two boundary entries. The contribution for that $k$ is bounded by $\beta^{-k}P_k(z)$. The polynomials through six marks are
$$
\begin{aligned}
 P_1&=4z^2,\\
 P_2&=10z^5,\\
 P_3&=\tfrac{15}2 z^5+12z^6+14z^7,\\
 P_4&=42z^7+8z^8+45z^9,\\
 P_5&=\tfrac92 z^6+\tfrac{21}2 z^7+30z^8+\tfrac{315}2 z^9+40z^{10}+77z^{11},\\
 P_6&=3z^8+\tfrac{7533}{64}z^9+\tfrac{1575}{32}z^{10}
              +\tfrac{8437}{16}z^{11}+48z^{12}+\tfrac{403}2 z^{13}.
\end{aligned}                                                        \tag{U6}
$$
The short enumeration and rational comparisons are in [uniform_check.py](uniform_check.py). The first two entries can be checked by hand. For $k=1$ the two segments coincide in time on neighboring sites, so only the two outward sides are available. The two spatial directions, $g(1)=2$ and $a_0=2$ give the stated result. For $k=2$ the spatial reversal is impossible as the end segments would overlap at the same site. For either monotone spatial walk both chronological orders have $a_0=a_1=2$, $m=1$ and $s=5$ because one of the last or first segments completely covers the middle one in time from an adjacent site. This gives $P_2$.

For the tail there is a convenient formula without permutations. With $k+1$ positive segment lengths and first direction up and last down, impose the single signed sum zero and ignore all other time restrictions. The change of variables from times to lengths with one length eliminated has absolute Jacobian one. If $b$ segments are up, the simplex integrals over the two sums of lengths, both equal to $x$, give
$$
 \int_0^\infty e^{-2\beta x}
       \frac{x^{b-1}}{(b-1)!}\frac{x^{k-b}}{(k-b)!}\,dx
   =\binom{k-1}{b-1}(2\beta)^{-k}.
$$
The sum of the factors $g(m)$ over time-direction words is at most
$$
        \frac{3}{2r}\big((1+r)^k-(1-r)^k\big)
$$
by counting odd numbers of turns. Count $2^k$ spatial words and bound $s z^s$ by $2(k+1)z^{2k+2}$. Write
$$
 q=\frac{2(1+r)z^2}{\beta},\qquad
 c_k=2^{-(k-1)}\binom{k-1}{\lfloor(k-1)/2\rfloor}.
$$
The contribution for each $k$ is at most
$$
 (k+1)q^k\,\frac{3z^2}{2r}c_k
       \left(1+\left(\frac{r-1}{r+1}\right)^k\right).               \tag{U7}
$$
The sequence $c_k$ is nonincreasing by the elementary binomial ratio. For $k\ge7$ use $c_k\le 5/16$, $z<1.285$, $q<0.41$. The coefficient after $(k+1)q^k$ is less than $0.56$.

## 6. Closed children

Closed curves require even $k\ge2$ since the spatial ring is bipartite. Start at the designated attaching segment in its sign orientation. In particular the chosen segment's up or down direction records its sign. Enumerate step words returning to the starting site. There is no division by the number of cyclic shifts, since the attaching segment is marked. For short walks $x_0=0,x_1,\ldots,x_{k-1},x_k=0$, take the cyclic rank word
$$
              (t_0,\ldots,t_{k-1})\text{ permuting }0,\ldots,k-1,
               \qquad t_k=t_0.
$$
Define $H_i,a_j,s$ as above, now with $k$ segments and $k-1$ time gaps. Let $g_0$ be the number of remaining sides of the designated segment $i=0$. The number of cyclic time turns is $m$, half of them annihilations. In addition to integrating the gaps, integrate a vertical translation of the whole loop, allowing all of $\mathbb R$ provided the designated segment overlaps the parent. Its volume is $\ell$ plus the duration of that segment. Consequently this configuration contributes
$$
   \frac{g_0\,2^{m/2}z^s}{\beta^k\prod_j a_j}
           \left(\beta\ell+\sum_{j\in H_0}\frac1{a_j}\right).       \tag{U8}
$$
Summing as in the code, the terms for $k=2,4$ are
$$
      \frac{z^2}{\beta^2}(4\beta\ell+2)
       +\frac{z^6}{\beta^4}(12\beta\ell+10).                         \tag{U9}
$$
For $k=2$ both segments again run over exactly the same time interval on neighboring sites, so each designated segment has one outward side. There are two choices of the spatial direction and two assignments of chronological ranks, with $a_0=2$ and $2^{m/2}=2$.

For $k\ge6$, we may bound the spatial word count by $2^{k-1}$, since after the first $k-1$ steps at most one step returns to the starting site, even on the ring. Use $g_0\le2$, $2^{m/2}\le r^k$, $s\le2k$. Given $b$ upward segments, integration of the $k$ positive lengths with signed sum zero gives
$$
   \binom{k-2}{b-1}(2\beta)^{-(k-1)}
$$
as in Section 5. This is the same measure as integrating the relative mark times with a single arbitrary time origin. For example, fixing the first mark as origin, the first $k-1$ consecutive signed lengths determine all other times with unit Jacobian, leaving one length to be determined by closure. The designated segment is no longer than the common sum of upward and downward lengths, whose mean under this integral is $(k-1)/(2\beta)$. Counting the $\binom{k}{b}$ direction words and summing by Vandermonde's convolution gives the bound
$$
     2\binom{2k-2}{k-1}
        (r z^2/\beta)^k \left(\beta\ell+\frac{k-1}{2}\right).
                                                                    \tag{U10}
$$
For $k\ge6$, $2\binom{2k-2}{k-1}/4^k\le 504/4096<1/8$. Set $q_c=4rz^2/\beta<0.48$ at $\beta=19.5$.

## 7. Children reaching both boundaries

The cost of these children tends to zero for large $t$, uniformly in the parent segment. For zero marks the two signs and two possible sides give at most $4z^2 e^{-\beta t}$. For $k\ge1$ reserve $e^{-\beta t/2}$ since the total vertical length is at least $t$. There are at most two starting boundary choices, $2^k$ spatial orders, $2^{k-1}$ intermediate direction words, a cost at most $r^k$ in turns (both end directions agree), and at most $2(k+1)$ possible attaching sides. Drop the final residual segment weight, and integrate the first $k$ positive lengths at rate $\beta/2$, using $z^{2k+2}$ for the side cost. This is bounded by
$$
          2 z^2 e^{-\beta t/2}
                \sum_{k\ge1}(k+1)(8rz^2/\beta)^k .
$$
The ratio is $2q_c<1$. In particular the error is $o(1)$ independent of $L$ and $\ell$.

## 8. Closing the tree induction

At $\beta=19.5$ the following one-child bounds suffice, summing the two possible sides of a parent segment of length $\ell$. The entries are rounded upwards. The checks in [uniform_check.py](uniform_check.py) use rational arithmetic and $z<1.285$, $1.414<r<1.415$.

| Type | Constant term | Coefficient of $\ell$ |
|---|---:|---:|
| Same boundary, $k\le6$ by (U6) | 0.460 | 0 |
| Same boundary, $k\ge7$ by (U7) | 0.017 | 0 |
| Closed, $k\le4$ by (U9) | 0.009 | 0.347 |
| Closed, $k\ge6$ by (U10) | 0.006 | 0.040 |

For example the second row uses $0.56\sum_{k\ge7}(k+1)(0.41)^k$, and the final row uses
$$
 \tfrac18\sum_{k\ge6,\ k\ {\rm even}}(0.48)^k(19.5\ell+(k-1)/2).
$$
The same bounds work at any larger $\beta$ since every term before the numerical replacement decreases with $\beta$. Adding Section 7 gives at most $0.492+0.387\ell+o(1)$, strictly less than $v+u\ell$ for all sufficiently large times. This proves (U4) and closes (U5).

For a root choose a curve touching the bottom. After allowing its descendants as in (U5), drop all restrictions except that it has boundary endpoints. Its initial site has $L$ choices, starting boundary two choices, spatial and temporal directions at most $2^k$ choices each, and the turn weight is at most $r^{k+1}$. Indeed maxima and minima alternate. The initial boundary fixes the first vertical direction, and the final direction determines the terminal boundary. The first $k$ positive lengths have integral at most $\beta^{-k}$ after the residual last-segment factor is dropped. Including zero marks, the root sum is at most
$$
                  C_0 L,\qquad C_0=\frac{2rz^2}{1-4rz^2/\beta}.
$$
This may overcount both roots and spanning trees. Every original spanning cluster was included at least once. With the previously reserved $e^{-at}$ per cluster, an unordered family of distinct selected clusters now costs at most the corresponding product divided by the factorial of their count. By (U2),
$$
    \mathbb E_{\rm schedule}\sum_b N((I-F)u_b)
       \le \exp(2 C_0 L e^{-at})-1 .                              \tag{U11}
$$
Choosing the signs of the single-turn bottom arcs only after specifying unsigned geometry is legitimate here because the selected top sites and spanning-cluster memberships do not change under reversing one such arc.

For a normalized sector input and fixed schedule, Schmidt decomposition gives $N(Fu_b)=p_b\exp S_{1/2}(\rho_{b,q})$ and $\sum_b N(u_b)=1$. It follows from (U11) and Jensen that the expected von Neumann entropy conditional on sector $q$ is at most $2 C_0 L e^{-at}$. This is uniform in the sector. For the original mixture, average the within-sector entropy with the prior weights. The entropy of the posterior charge itself tends to zero at the times under consideration, by the charge-line bound and discrete Gibbs estimate of [lines.md](lines.md), since $G-a>20>3.54715$. Hence for every $c>1/a$ at time $t=c\log L$ in the rescaled units, $s_2(t)\le\mathbb E S(\rho_b)\to0$. Let $a$ increase to $G-20$ and restore physical units. This proves (U1).

## 9. A simpler bound without the short enumerations

The same argument gives the sufficient constant $26.5$ in place of $20$ using only $P_1,P_2$ and the two-mark closed curve, all evaluated directly above. Take $u=v=1/2$ and $\beta=26$, so $q<0.307$, $q_c<0.36$. For same-boundary arcs with $k\ge3$ use (U7) with $c_k\le1/2$. The coefficient after $(k+1)q^k$ is at most $0.90$. For closed curves with even $k\ge4$ use (U10) with $2\binom{2k-2}{k-1}/4^k\le 5/32$. Thus the entire one-child cost before Section 7 is bounded by
$$
\begin{aligned}
 &\frac{4z^2}{26}+\frac{10z^5}{26^2}
       +0.90\sum_{k\ge3}(k+1)(0.307)^k\\
 &\quad+\frac{z^2}{26^2}(104\ell+2)
      +\frac{5}{32}\sum_{k\ge4,\ k\ {\rm even}}(0.36)^k
                       \left(26\ell+\frac{k-1}{2}\right)
 <0.483+0.333\ell .
\end{aligned}
$$
This again leaves slack for Section 7 and requires no computational input.
