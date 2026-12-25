# Four units of degree with a positive residue

Use the notation of [the all-height proof](thin.md). We prove the following result without any restriction on height or twist.

**Theorem.** Suppose $W=4q+3r$, $0<r<q$, and $q\ge 6r$. The three-color winding polynomial on the line with vertical residue $r$ and primitive step $(p,q)$ is elementary-positive.

Here $r$ denotes the residue, so there are still three colors. Put $N=Wd$ and $z=rd$. The proof compares the number of single matchings at an intermediate slope with a bound on the number of ways to color the complement of a sparse matching. Two different directions of essential cycles must be considered in the latter bound.

## 1. The coefficient at issue

In this degree the only elementary coefficient with positive smallest exponent is
$$
                   C_{211}-2C_{220}-C_{310}+4C_{400}.
 \tag{F1}
$$
All coefficients with smallest exponent zero are nonnegative by fixing a color of index zero and using the two-color boundary argument in [the main proof](solution.md). This applies with the shifted origin in the present normalization, since the indices are still nonnegative. The same argument gives $C_{211}\ge2 C_{220}$ by switching the pair with indices two and zero while keeping index two fixed. Thus we may assume $C_{310}>0$.

Use the proportions $P,E,S$ for north, east and stay edges and put
$$
  u=c+Wp/q,\qquad t=(1+2u/d)/3.
$$
Here $t$ is signed. Along the line $E=1/3+(u/d)(P-1/3)$. By [the intersection inequality](polygon.md), $|t|\,|P_i-P_j|\le P_k$. Apply this to the colors of indices three and one in a coloring counted by $C_{310}$. Thus
$$
                        |qt|\le r/2 .                              \tag{F2}
$$

## 2. Upper bound using index zero

Fix a matching of index zero. Write $P_0=r/W$ and $E_0$ for its north and east proportions. As in [the sparse matching bound](sparse.md) there are at most $(\binom Wr)^d$ choices, and the complementary two-color graph has at most $z$ contractible cycles. Let $h$ be their number, and let $k$ be the number of essential cycles. For each such fixed matching consider its contribution to
$$
                            2C_{220}+C_{310}-4 C_{400}               \tag{F3}
$$
using the ordering shown, with the index-zero matching last. There is always a common factor $2^h$ whenever the remaining orientations are allowed. If $k=0$ the multiplier is at most two. When the essential class is parallel to $v=(p,q)$, all orientations remain on the line as soon as one is allowed. The remaining indices add to four, so $k$ is two or four. The multipliers in these cases are respectively $2\cdot2+1=5$ and $2\cdot6+4-4=12$ by the binomial counts.

For an essential class $w=(a,b)$ nonparallel to $v$, only the term with indices two and two can contribute. This requires $k$ even and gives multiplier $2\binom{k}{k/2}\le2^k$ for $k\ge2$. To control $k$ orient all the essential cycles the same way, retaining the original fixed matching. This new coloring need not be on the given line. For a vector $w$ write $D(w)=(Wa+cb,db)$, the changes in east and north counts. Let
$$
       (X,Y)=kD(w)/N,\qquad L(x,y)=(1+P_0)x+(1-E_0)y.
$$
The two remaining matchings have north sum $1-P_0$, east sum $1-E_0$, and differences $Y,X$. Substituting in (G1) of [the polygon argument](polygon.md) gives
$$
                  |L(X,Y)|\le2P_0,\qquad |Y|\le1-P_0.
$$
On the other hand $L(D(v))=2tdq$ by the line relation, and $|\det(D(w),D(v))|\ge N$ by integrality and nonparallelism. Taking the determinant in the coordinates $(L(x,y),y)$ gives
$$
   (1+P_0)k\le 2dq\big(P_0+|t|(1-P_0)\big).
$$
By (F2) this implies
$$
           k\le z\frac{6q+2r}{4q+4r}<\tfrac32 z .
$$
Consequently (F3) is bounded above by
$$
                    \left(\binom Wr\right)^d 2^z
                             \max(12,2^{3z/2}).                    \tag{F4}
$$

## 3. Lower bound from flippable faces

It suffices to count **single** matchings of index two. Each is the first color of a triple counted by $C_{211}$. Indeed the sum of the remaining heights is twice the height of index one. Their difference in any coloring is therefore even in both coordinates. As the essential cycles in this complement have primitive class up to sign, there are evenly many of them, and we can orient half each way to realize equal heights.

The required proportions at index two are
$$
    P=\frac{2q+r}{W},\qquad E=\frac{q+r+qt}{W},\qquad
    S=\frac{q+r-qt}{W}.
$$
In particular $P<1/2$ and $P/2\le E,S\le P$ by (F2). We construct at least $\varphi^{NP}$ such matchings, where $\varphi=(1+\sqrt5)/2$.

Index the faces of the honeycomb by the dual triangular lattice. Direct the steps crossing north, east and stay edges by $(1,0),(0,-1),(-1,1)$ respectively. These steps form directed triangles around the primal vertices. This follows also by contracting stays to see a square lattice with the third dual step across the split vertex. On faces define
$$
                    f(x,y)=Px-Ey\pmod1,\qquad 0\le f<1.
$$
The function is periodic since $WP$ and $cP-dE$ are integers by the specified matching height. On a directed dual edge of type $j$ with increment $\alpha_j=P,E,S$ respectively, occupy the primal edge if $f+\alpha_j\ge1$ at its start. Indeed the phase increases by $\alpha_j$ modulo one, and the increments around each directed triangle sum to one, giving exactly one occupied edge at each primal vertex. Summing phase changes over all steps of any type gives exactly $N\alpha_j$ occupied edges of that type.

The phase image has some order $m$ and consists of the equally frequent values $0,1/m,\ldots,(m-1)/m$. Put
$$
          b=mP,\qquad l=\lfloor b/2\rfloor,\qquad h'=\lceil b/2\rceil.
$$
The three integer step sizes $mP,mE,mS$ lie in $[h',b]$ and $2b<m$. Select all faces whose integer phase is in the first $l$ or last $h'$ residues. In the first group all incoming steps wrap and outgoing ones do not. In the last group the opposite holds. Hence each selected face is flippable, since incoming and outgoing steps alternate around it. There is no self-identification of corners of one hexagon. Two different corners of the same bipartition class could coincide only if a neighbor displacement on the dual lattice were a period, whereas the phase changes by a nonzero amount on every neighbor displacement.

No two faces in the same group are adjacent, and no step from the first group reaches the last since $2b<m$. A step of size $b$ from the last group cannot reach the first either, since its least possible residue after wrapping is $b-h'=l$. Thus all conflicts run from the last to the first by the east or stay steps. The simple adjacency graph on the selected faces has maximum degree two and is bipartite. It has exactly $NP$ vertices. Its independent sets number at least $\varphi^{NP}$. For a path the count on $j$ vertices satisfies the Fibonacci recursion with initial values one and two, and for an even cycle it equals $\varphi^j+\varphi^{-j}$ by the same recursion after conditioning on one vertex.

Each independent set permits simultaneous hexagon flips, preserving the winding. Distinct sets give distinct matchings. Otherwise their symmetric difference has zero boundary modulo two, hence is constant on the connected dual graph. It cannot contain every face since fewer than half were selected. This proves
$$
                     C_{211}\ge\varphi^{d(2q+r)} .                \tag{F5}
$$

## 4. Comparison

For $x=q/r\ge6$, using $\binom Wr\le(eW/r)^r$, the ratio of (F5) to the first two factors of (F4) is at least
$$
                  \left(\frac{\varphi^{2x+1}}{2e(4x+3)}\right)^z .
$$
The base is increasing by logarithmic differentiation, and at six it is $\varphi^{13}/(54e)>7/2$. Thus for $z\ge2$ this exceeds $\max(12,2^{3z/2})$ and proves (F1) is nonnegative.

Finally $z=1$ means $r=d=1$. The index-zero horizontal coordinate $(1-c-4p)/3$ is integral. Hence
$$
                     3qt=q(1+2c+8p)+6p
$$
is divisible by three and of absolute value at most $3/2$. It must vanish. Then $q\mid 6p$, forcing $q=6$ by primitivity and $q\ge6$. But now $1+2c+8p=-p$ is divisible by three, impossible. Thus $C_{310}>0$ was excluded in this last case. This completes the proof.
