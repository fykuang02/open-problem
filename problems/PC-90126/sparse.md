# From three units to a quarter of the area

Use the notation of [the all-height proof](thin.md). Suppose the normalized degree is three, so that $W=3(q+r)$. The letter $r$ is the vertical residue. We prove the elementary coefficient inequality
$$
                     C_{111}\ge3(C_{210}-C_{300})                   \tag{S1}
$$
whenever $q\ge3r$, with no restriction on $d$. For $r=0$ see Section 3 there. Assume $r>0$. We only need consider a nonzero slice, in which case its centroid is an integer point of the line. In fact the mean of the three integer indices is one. Thus $3\mid W$ and $3\mid(d-c)$.

## A lower bound at the center

Write $N=Wd$, $n=N/3$. We claim
$$
                         C_{111}\ge (141/50)^n.                    \tag{S2}
$$
The hexagonal faces have a periodic proper three-coloring by classes $A,B,C$, given on their triangular lattice by the difference of the two cell coordinates modulo three. Neighbor differences are $(1,0),(0,1),(1,-1)$ up to sign. The divisibilities above are exactly what is needed for periodicity. Each vertex sees all three face classes and each class consists of $n$ disjoint hexagons covering the vertices. In particular no two corners of one face are identified. Otherwise two of its distinct lifts in the plane would meet at a vertex with the same face class. This also handles thin quotients, where neighbors of a face may repeat.

Give all $BC$ edges color zero. On each $A$ face independently color the other six edges alternately one and two using either order. Each color uses equal numbers of all three edge types, since alternate edges of a hexagon have one of each type. Hence the three heights are at the center. Record the color on the three $AB$ edges of each $A$ face as its bit. The three $AC$ edges have the other color.

Choose any independent subset $T$ of the $B,C$ faces, meaning no two share an edge. They also cannot share a vertex. A chosen face can be flipped by exchanging zero and one other color around it if the three bits on its neighboring $A$ faces are equal. These equalities, with at most two independent constraints per face, have probability at least $4^{-|T|}$ for uniform bits. A flip preserves all windings. All outcomes counted this way are distinct. From the final coloring one reads off the selected $B$ faces by the presence of zeros on their $AB$ edges, and likewise the selected $C$ faces from the $AC$ edges. Undoing the flips then determines all initial bits.

Consequently $C_{111}\ge 2^n\sum_T4^{-|T|}$. In this sum choose the $B$ faces first with independent probability $1/5$, extracting a factor $(5/4)^n$. Each $C$ face $j$ then contributes $1+I_j/4$, where $I_j$ indicates that no neighboring $B$ face was chosen. These factors are nonnegative decreasing functions of independent bits, so their mean product is at least the product of their means. For completeness, two decreasing functions have nonnegative covariance for a single bit by multiplying their same-sign differences. Induction by conditioning on the last bit proves it for any number of bits, and a product of nonnegative decreasing functions is decreasing. Since $\mathbb E I_j\ge(4/5)^3$, we obtain
$$
  C_{111}\ge \left[2\cdot\tfrac54\left(1+\tfrac14(4/5)^3\right)\right]^n
            =(141/50)^n .
$$
If $n=4$ this lower bound can be increased by twelve. In that case there are four faces of each class. For each of the twelve choices of a pair of $B$ faces or a pair of $C$ faces alone, all four initial bits agree with probability $1/8$. This improves $4^{-2}$ by at least $1/16$ for each choice before multiplying by $2^4$. If $n=5$, use each of the twenty choices of three faces from a single one of the two classes. The improvement is at least $20\cdot2^5(1/16-1/64)=30$ since all five bits agree with probability $1/16$.

## Counting the sparse matching

Fix the color of index zero in the ordered triple $(2,1,0)$. Its $r$ north inputs in each row determine that matching once their locations in all rows are given. Indeed, its outgoing north positions then follow from the subsequent inputs and twist. As in [the entropy argument](transfer.md), conservation gives all increments of its horizontal indicator around each row, and the horizontal indicator cannot be identically one. Thus there are at most $\binom Wr^d$ choices of the fixed matching, where this denotes $(\binom Wr)^d$.

For each contributing choice, the remaining pair has either one or three essential cycles. Their classes are $\pm(p,q)$ and the net difference is one. More than three would give a negative index on orienting them alike. Each contractible cycle uses a cap in some row. Indeed it cannot consist only of horizontal and stay edges since an entire such row circle is essential. Lift the cycle to the plane and use a highest row it visits. Some segment in that row joins two incoming north edges. Each cap needs a black site with an outgoing north edge of the fixed third color, so there are at most $rd$ contractible cycles altogether.

With one essential cycle each fixed matching contributes $2^h$ to $C_{210}$ and zero to $C_{300}$, with $h$ the number of contractible cycles. With three it contributes $3\cdot2^h$ and $2^h$ respectively. Therefore
$$
                  C_{210}-C_{300}\le 2\left[2^r\binom Wr\right]^d . \tag{S3}
$$

## Comparison for all sizes

Put $R(W,r)=(141/50)^{W/3}/(2^r\binom Wr)$. Since $W\ge12r$, each unit increment in $W$ raises this ratio by a factor at least $(141/50)^{1/3}11/12>5/4$. At $W=12r$ the ratio increases strictly with $r$. Indeed the binomial growth factor is
$$
 \frac{\binom{12r+12}{r+1}}{\binom{12r}r}
      =12\prod_{j=1}^{11}\frac{12r+j}{11r+j}
      <12(12/11)^{11}<(141/50)^4/2 .
$$
Direct substitution gives $R(12,1)>2.63$, $R(24,2)>3.62$ and $R(72,6)>6.39$. For $d\ge2$ this proves $R(W,r)^d>6$. For $d=1$ and $W>12r$ one has $W\ge12r+3$, so for $r\ge2$ the same comparison suffices. For $r=1$ and $W=15$, direct substitution gives $(141/50)^5+30>180=6\cdot 2\cdot 15$ using the improved bound at $n=5$. For larger widths at $r=1$ the comparison already suffices.

It remains to take $d=1,W=12r$. Now $q=3r$ and $u=c+4p$ is integral. Index three would require a north count of $10r$ and an east count of $(4+6u)r$ by (1) of the all-height proof. This is impossible since the latter must lie between zero and $2r$. Hence the factor two in (S3) may be dropped, and $R(W,r)>3$ suffices, which holds for $r\ge2$. For $r=1$ the improved central bound $(141/50)^4+12>72=3\cdot2\cdot12$ suffices. This proves (S1).
