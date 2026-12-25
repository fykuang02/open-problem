# Uniform elementary positivity transverse to the rows

This is a partial result for [PC-90126](https://openrsi.foundation/openrsi-physics/commons/p/PC-090126/), [Pylyavskyy's toric line conjecture, Conjecture 1.3](https://arxiv.org/pdf/2612.21013#page=5). [Qian's reduction, Theorem 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/2007) identifies the all-one overlays on twisted honeycombs in **all** directions as a sufficient family for the three-color problem. Earlier all-height results cover horizontal slices at widths [three](https://github.com/OpenRSI-Foundation/physics-commons/issues/2007) and [six](https://github.com/OpenRSI-Foundation/physics-commons/issues/2087). We treat nonhorizontal lines, allowing unbounded widths.

## Theorem

Use the quotient by $\mathbb Z(W,0)+\mathbb Z(c,d)$ of the honeycomb whose black cell $(x,y)$ connects to the white cells $(x,y),(x+1,y),(x,y+1)$. Let $W,d\ge1$ and $0\le c<W$. Keep edge labels even when parallel. Let every edge be used once in total by three ordered matchings. There is a numerical constant $C$ such that for any **nonhorizontal** primitive direction $(p,q)$, written up to sign with $q>0$, the polynomial of the question lies in $\mathbb Z_{\ge0}[e_1,e_2,e_3]$ for every line of that direction whenever
$$
           1\le q\le W,\qquad
           d\ge\exp\!\left(C\frac{W^3}{q^2}\log(2W/q)\right).
 \tag{1}
$$
For $q>W$ the conclusion is automatic at every height since there is at most one possible height vector on the line. In particular $d\ge\exp(C W^3\log(2W))$ suffices **simultaneously** for all nonhorizontal directions. There is no bound on the slope and the line, direction and twist may all vary with the size.

One may take $C=10^4$ by [tracking the constants](constants.md). The bound is very large. Its main use is uniformity as the width grows. We do not obtain the general three-color conjecture from this result. Independently, [the small-width proof](thin.md) gives the nonhorizontal result for $W\le 6$ at **all heights**, and also gives a sufficient criterion at arbitrary width and height when at least one of the three edge counts changes by at least $2Wd/9$ in a primitive step. Together with the horizontal results above and the zero slice for $3\nmid W$ in the horizontal case, all directions at $W\le6$ follow.

## 1. Heights, elementary coefficients and the boundary

Use the stay reference and the displayed period basis. Changing reference just translates all heights and the line. First orient its primitive direction as $v=(p,q)$ with $q>0$. Use indices $0,\ldots,H$ between the extremes on the line among **all individual matchings**, as in the question. The zero polynomial needs no proof. An ordered decomposition is a proper edge coloring with three labeled colors. For color $i$ let $(a_i,b_i)$ be its height. The number of its north edges is $db_i$ by summing displacements. Every row meets $b_i$ incoming vertical edges of this color by color conservation. Its number of east edges is $Wa_i+cb_i$. The three heights sum to $(d-c,W)$. Necessarily $H\le W/q$ and all monomials of the winding polynomial $F$ have the same total degree $D\le3H$.

Label partitions by triples $\lambda=(l_1,l_2,l_3)$ of weakly decreasing indices summing to $D$. Denote by $C_\lambda$ the count with this particular ordered triple, or zero if absent. It is the same for every permutation. Put
$$
        E_\lambda=e_1^{l_1-l_2} e_2^{l_2-l_3} e_3^{l_3}.
$$
Write $A_{\lambda\mu}$ for the coefficient of $x^\mu$ in $E_\lambda$. It is one for $\mu=\lambda$. It vanishes unless $\lambda$ dominates $\mu$, that is $l_1\ge\mu_1$ and $l_3\le\mu_3$. Indeed each factor uses distinct variables, and equality at the leading monomial forces their choices. Also $A_{\lambda\mu}\le3^W$ by evaluation at ones. The symmetric polynomial therefore has the triangular integral expansion
$$
       F=\sum_\lambda a_\lambda E_\lambda,\qquad
       a_\mu=C_\mu-\sum_{\lambda\succ\mu}a_\lambda A_{\lambda\mu}.
 \tag{2}
$$
Strict dominance is denoted by $\succ$. No partition outside the index box occurs. Under reversing the line the polynomial becomes $e_3^H F(x_1^{-1},x_2^{-1},x_3^{-1})$. Each $E_\lambda$ is sent to $E_{(H-l_3,H-l_2,H-l_1)}$, so it suffices to handle this one orientation.

If $l_3=0$, set $x_3=0$ and fix the matching of color three at that endpoint. For every such choice the two remaining colors have fixed edge counts. The alternating-cycle argument below gives a nonnegative polynomial in $x_1+x_2,x_1x_2$ for their allowed assignments. It follows by uniqueness that $a_\lambda\ge0$ for this entire boundary. Line reversal proves the same for $l_1=H$. This argument extends to a boundary at which no triple is attained.

## 2. Balancing in a fixed pair of colors

Here we recall the two-color switch used in [Pylyavskyy, Proposition 4.1](https://arxiv.org/pdf/2612.21013). On fixing the third color, the complement is a union of even alternating cycles. Contractible cycles can be colored independently without changing heights. The essential cycles, if any, have parallel primitive classes up to sign. Indeed an embedded essential simple curve on a torus has an integer dual meeting it once, and disjointness forces zero intersection. This argument includes bigons with distinct parallel edges.

If the class is not parallel to the line, the difference of the two heights must vanish, so any allowed pair contributes a power of $x_1x_2$ when those are the two variables. Otherwise every independent orientation choice of each essential cycle changes one index by one and the other by minus one. Once one choice is allowed, all are. The enumerator is a constant multiple of $(x_1x_2)^r(x_1+x_2)^m$ with $m$ the number of essential cycles and $r\ge0$ the smallest possible index. This proves the assertion about the boundary and also the following comparison.

Suppose two color indices have gap $g\ge2$. In a coloring with these indices the two-color cycles have oriented total class $g v$, orienting the larger color black to white and the smaller one in reverse. If $r_+,r_-$ count essential cycles oriented along $v,-v$, respectively, then $r_+-r_-=g$ and $r_++r_-\le W/q$ by counting intersections with a horizontal cut. Switching one positive cycle gives a coloring with the gap reduced by two. Call this an elementary balancing step. The switching map with the cycle marked is reversible. Its image has a negative cycle and at least one positive cycle, since the original positive count was at least two. The original coefficient is at most the new one, also seen from the binomial coefficients in the two-color decomposition.

In fact, let $\lambda$ and $\mu$ denote the original and new triples up to reordering, and $C_\mu^{\rm opp}$ the new count having essential cycles of **both** classes $v,-v$ for this specified pair. When the new gap is zero, other primitive classes can occur in other fibers and do not enter this count. Even if the new gap is zero, in a fiber with $r_+,r_-$ at the source the new count has $r_+-1,r_-+1$. Counting the marked switches gives the ratio $(r_-+1)/r_+\le1$ of the old to the new count in this fiber. Hence
$$
                         C_\lambda\le C_\mu^{\rm opp}.
 \tag{3}
$$
The third color and the pair labels are kept fixed during the count.

## 3. Interior domination

Let $\mu$ have all indices strictly between zero and $H$. Suppose $\lambda\succ\mu$ and $C_\lambda>0$. A sequence of elementary balancing steps reaches $\mu$ up to permutations. For triples this can be seen by taking a sorted current triple and its prefix-sum excesses over $\mu$. If both excesses are positive, transfer one unit from the first to the last. If just one is positive, transfer across that cut between the two adjacent entries. The donor exceeds the receiver by at least two because the target is sorted. Sorting the result can only increase prefix sums, so it still dominates the target. The sum of squares strictly decreases. The counts do not decrease at any step.

Apply (3) to the **last** step. Its source has a coloring. Thus [the interior margin](polygon.md) gives a distance at least $1/(24W^2)$ from the boundary of the row polygon for the new proportions. All three row contents are positive. The [two-row construction](rows.md) shows how to join ends of opposite colors in a strip. Using the [tilted transfer conditioned at integer counts](transfer.md), the [iterated strip estimate](speed.md) bounds the fraction with opposite vertical windings $q,-q$ for this pair. In particular (T7) shows, uniformly under (1) with $C$ sufficiently large, that
$$
              C_\lambda\le C_\mu^{\rm opp}
                        \le 3^{-W}(W+1)^{-4} C_\mu .
 \tag{4}
$$
Indeed the exponent $d\exp(-C' MJ)$ in (T7) dominates $W\log3+4\log(W+1)$ since $MJ\le (W^3/q^2)\log(2W/q)$, increasing the constant of (1) if needed. This estimate compares exact coefficients at the required integer winding and with the given twist.

Induct down the dominance order in (2). The already treated terms satisfy $0\le a_\lambda\le C_\lambda$. On the boundary the lower bound is known and the upper follows from (2). For interior $\mu$, if all dominating counts are zero there is no subtraction. Otherwise (4), the bound $A_{\lambda\mu}\le3^W$ and at most $(W+1)^3$ triples show that the entire subtraction is at most $C_\mu/(W+1)$. Thus $0\le a_\mu\le C_\mu$ in all cases. This proves (1).
