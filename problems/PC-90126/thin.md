# Nonhorizontal slices of twisted honeycombs

Consider the all-one overlay with three colors on the quotient of the stay, east, north honeycomb by
$$
 \Lambda=\mathbb Z(W,0)+\mathbb Z(c,d),\qquad
 W,d\ge1,\quad 0\le c<W.
$$
Throughout this note the symbols are local. Use the stay matching as reference. Parallel edges are distinct, including for $d=1$. For a nonhorizontal primitive line orient its direction as $(p,q)$ with $q>0$ in this basis.

**Theorem.** Every nonhorizontal line has elementary-positive polynomial if $W\le6$. The following results hold also for arbitrary $W$.

* If $W=3q$, or if $W=4q$ and $3\nmid q$, the conclusion holds for every $c,d,p$. More generally it holds for $W=4q$ whenever $r=0$.
* If $r$ is the common residue of the vertical winding on the line modulo $q$, taken in $[0,q)$, the conclusion holds whenever $(W-3r)/q\le2$. In particular it holds for $q>W/3$.
* For $W=3q+3r$ and $q\ge2r$ the conclusion holds by [the sparse matching bound](sparse.md) and [the orbit count](orbit.md). For $W=4q+3r$ and $q\ge6r$ it holds by [the four-unit argument](four.md) and the zero-residue case below. Thus **all lines with $q\ge 2W/9$** are covered. In fact if the slice is nonzero, the normalized degree $(W-3r)/q$ is then at most four, and degrees three and four satisfy the two displayed conditions respectively.
* For lines with $r=0$, the entire restriction to two nonzero variables before the common shift has the explicit form in Section 2.

There is a coordinate-free way to use the $2/9$ criterion. Put
$$
  (\Delta_E,\Delta_N,\Delta_S)=(Wp+cq,dq,-Wp-(d+c)q).
$$
Then $\max(|\Delta_E|,|\Delta_N|,|\Delta_S|)\ge 2Wd/9$ is sufficient, including for directions horizontal in the original frame. In fact the three entries are changes in edge counts in one primitive step. Any permutation of edge types is induced by an invertible integral coordinate map on black cells and the same map plus a fixed translation on white cells. To see this, send the stay type to a chosen type and the two basis vectors to the differences between the other two types and that one. These differences are a unimodular basis. Reexpress the resulting period lattice in horizontal triangular form, of unchanged area. After reversing the line if necessary, the new ratio $q'/W'$ is the chosen absolute count change divided by that area. The change of reference translates all heights, so the assertion follows from the nonhorizontal case.

Together with the horizontal results of [Qian, Theorem 2](https://github.com/OpenRSI-Foundation/physics-commons/issues/2007) and [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2087), this covers **all lines** for $W\le6$. Indeed a horizontal slice can contribute only for $3\mid W$. The proof below treats the other directions directly. We use the row convention of Qian, also described in Section 2 of Zhang and Cui. In the small-width argument the only finite certificates needed are for $W=5,6$ and $q=1$. The large-step proof at larger widths also uses the finite certificate of [the orbit count](orbit.md).

## 1. Winding coordinates and switching

Write $a_i,b_i$ for the two coordinates of color $i$, and $E_i,N_i,S_i$ for its numbers of east, north and stay edges. Summing the displacements in a lifted matching gives
$$
 E_i=Wa_i+cb_i,\qquad N_i=db_i,\qquad S_i=Wd-E_i-db_i.
$$
The three matchings use each edge once. Hence $\sum b_i=W$, $\sum a_i=d-c$ and the line must pass through $((d-c)/3,W/3)$ in real coordinates. Otherwise the slice is zero. Set
$$
 u=c+Wp/q.
$$
As a function of $b=b_i$ the required east count and the stay count are
$$
 E_b=W(d-u)/3+ub,\qquad S_b=d(W-b)-E_b.                   \tag{1}
$$
Since $(p,q)$ is primitive, a point with integer coordinates on the real line through the given lattice line belongs to that lattice line. All $b_i=r+qj_i$ with $j_i\ge0$. Set $n=(W-3r)/q$ and use zero if this is not a nonnegative integer. The polynomial before the common shift is
$$
 P=\sum_{j_1+j_2+j_3=n} C_{j_1j_2j_3}x_1^{j_1}x_2^{j_2}x_3^{j_3}.
$$
Here $C_{ijk}$ counts one **ordered** triple of windings. The actual starting height on the line among all perfect matchings may differ from the chosen origin. The actual polynomial is $P$ times a power of $e_3$. A negative power introduces no negative elementary exponent in the final result, by uniqueness of the Laurent elementary expansion of a symmetric polynomial. Reversing the line inverts the variables up to another common shift, sending $e_i$ to $e_{3-i}/e_3$ with $e_0=1$. Thus we may prove the result in this orientation and normalization.

For a fixed pair of colors orient one matching forward and the other backward. Their union decomposes into embedded disjoint alternating cycles. Each essential cycle has primitive homology, and they all have the same class up to sign, by the annulus obtained on cutting along one of them. Thus if the two normalized exponents differ by $h>0$, the essential classes are $\pm(p,q)$, with net $h$ copies in the positive direction. Swapping colors on one positive cycle transfers one unit from the larger exponent to the smaller. If their exponents are equal, a cycle of the required class can still be switched. Other essential classes then do not participate in such a switch.

In degree two, $C_{110}\ge 2 C_{200}$ even with arbitrary $r$. To see this, fix the third matching. If the coefficient $C_{200}$ has a contribution, all essential cycles in the remaining two-factor have class $\pm(p,q)$. The orientations are independent and the contractible cycles contribute a common factor. There might be more than two essential cycles when $r>0$. But an orientation with more than two positive cycles in excess of negative ones is impossible, since that would force the smaller normalized exponent to be negative. In particular orienting all essential cycles the same way shows that there are exactly two. Thus the ratio of contributions is two. The decomposition
$$
 P=C_{200}e_1^2+(C_{110}-2C_{200})e_2
$$
proves the claim. Degrees zero and one are immediate.

We will use the following general form of the same observation. Fix the third color. If an ordered pair of exponents $(t,0)$ occurs with $t>0$, then there are exactly $t$ essential cycles, since one can orient all of them in the same direction without leaving the line. Its contribution with redistributed exponents $(t-j,j)$ is multiplied by $\binom tj$. In particular
$$
 C_{t-j,j,k}\ge\binom tj C_{t,0,k}.                              \tag{2}
$$

## 2. Exact boundary for $r=0$

Suppose further that $r=0$. Then $q$ divides $W$ whenever a triple is feasible, and $n=W/q$. Consider a color with $b=0$. In each horizontal row every site has one incoming vertical and one incoming horizontal edge at its white vertex. Write their colors as $s_i,h_i$ at column $i$. They must differ. The stay edge takes the remaining color. At the black vertex the outgoing horizontal and vertical colors $h_{i+1},t_i$ are $h_i,s_i$ in either order. Close the row with $h_W=h_0$. Comparing the input and output multisets shows that the vertical word has the same contents in every row, and $b_j$ is the multiplicity of color $j$ in that word. The top word is closed by applying $L^c$, with $L$ the left rotation.

The absent vertical color must be either horizontal throughout a row or on every stay edge there. Indeed, if it occurs on one horizontal edge then it must continue horizontally since it cannot exit vertically. In a horizontal row of that color $t=s$. In a stay row the horizontal input at $i$ is the other of the two available colors than $s_i$, forcing $t=Ls$. These are the only choices even for a constant vertical word.

Let $m$ be the number of stay rows for the absent color. Equation (1) requires
$$
 W(d-m)=E_0,\qquad m=(2d+u)/3.
$$
If $m$ is not an integer in $[0,d]$, the boundary is zero. For any placement of the $m$ rows, closure is $L^{m+c}s=s$. For each of the two remaining colors, the east count is $m(W-b)$, because the horizontal inputs on a stay row are complementary to the vertical inputs at each site.

If the two remaining vertical counts differ, the two affine functions $m(W-b)$ and $E_b$ must agree identically. This forces $u=-d/2$ and $m=d/2$. In this case $m+c=-Wp/q$ and $\gcd(W,m+c)=W/q=n$. Each word is a block of length $n$ repeated $q$ times. Hence
$$
 P(x_1,x_2,0)=\binom d{d/2}(x_1+x_2)^n \qquad
             (u=-d/2,\ d\text{ even}).                            \tag{3}
$$
The displayed counts obey (1), so no further winding restriction is required. In any other case with $m$ integral only the equal counts $b=W/2$ are possible. If $n$ is even and $g=\gcd(W,m+c)$ is even, we get
$$
 P(x_1,x_2,0)=\binom d m\binom g{g/2}(x_1x_2)^{n/2}.              \tag{4}
$$
Indeed a binary word of period dividing $g$ is obtained from an arbitrary block of length $g$, which must be balanced. Equation (1) holds at $W/2$ since the two remaining east counts agree and sum to $Wm$. In the other parity cases the boundary is zero. These formulas include $m=0,d$.

## 3. Three and four units of width

In nonzero slices with $W=3q$ or $4q$ and $r>0$, one has $n\le2$ or $n\le3$, respectively. In the latter case $n=3$ would require $q=3r$, an exception outside our general assertion. We now assume $r=0$.

For $n=3$ the expansion is
$$
 C_{300}e_1^3+(C_{210}-3C_{300})e_1e_2+
           (C_{111}-3C_{210}+3C_{300})e_3.                       \tag{5}
$$
The middle coefficient follows from (2). In fact
$$
                      C_{111}\ \ge\ 3 C_{210}.                 \tag{6}
$$
Fix an unordered pair of colors, and designate which one has exponent two. For each coloring with exponents two and zero on the pair, and one on the third color, there are two choices of cycle to switch. This produces balanced colorings in which the pair has two opposite essential cycles of the given direction. There is a unique inverse with the designated larger color. Indeed the two colors in a balanced coloring have a total of $2dq$ north edges, and each essential cycle of that direction needs at least $dq$. Thus all $2dq$ north edges must be used on the two cycles, each of which uses north edges only in one orientation. In particular no arc of these two colors inside one row can join two bottom inputs. Such an arc would have to use one north input of each color and would put both orientations on the same cycle.

For any balanced coloring at most two unordered pairs can have this property. Here is a row argument. Suppose a row with all three vertical colors has no arc joining two bottom inputs in any pair of colors. Its horizontal color must change somewhere, since a constant horizontal color cannot occur in the vertical word. At a change $h_i=B$ to $h_{i+1}=A$ we have $s_i=A$. Call the third color $C$. The $A,C$ arc from this input crosses the stay edge of color $C$ and continues along the horizontal edge of color $A$. Up to and including the next horizontal change the inputs are never $A$. If the first input other than $B$ in that stretch is $C$, the arc reaches it, since at all earlier unchanged sites it continues through a stay edge of color $C$. This would connect two bottom inputs. Therefore the entire stretch has input $B$ and the next horizontal change returns to $B$. Iterating around the row leaves only the two input colors $A,B$, a contradiction. The argument uses the input ends before joining successive rows, so also works at height one.

Counting the three unordered pairs proves $6C_{210}\le2C_{111}$. This proves (6).

### Three units with a positive residual count

For $n=3$ and $0<2r\le q$, the last coefficient of (5) is nonnegative by [the sparse matching argument](sparse.md) at $q\ge3r$ and [its orbit extension](orbit.md) for $2r\le q<3r$. The middle one again follows from (2). This suffices for the stated theorem on this range. For an independent strengthening on a smaller range we now prove (6) as well.

In fact (6) holds for $n=3$ and $0<4r<q$ as well. The same switching count applies. If a balanced coloring has opposite essential cycles of class $\pm(p,q)$ in one pair, it has exactly two such cycles. Otherwise orienting them all in the same direction would give a negative normalized exponent. It suffices to rule out a balanced coloring with this property in all three pairs at once.

Fix an arbitrary row of such a putative coloring. For each pair, at least $2q$ bottom inputs of that pair are needed on the two essential cycles. More precisely, the cyclic word $s$ projected to the pair contains an alternating subsequence of length $2q$. To see this, traverse the horizontal cut immediately below the row and record just its intersections with those two cycles. The cycles oriented by the color difference have opposite classes, so their union with these orientations bounds one of the two complementary annuli up to a global reversal. The signs of the intersections along the cut alternate since it enters and leaves this annulus. Consecutive intersections with the same cycle can be deleted in pairs while preserving alternation and the signed intersection count of each cycle. After all such deletions the recorded cycles alternate. Their respective signed intersection counts are $\pm q$, so exactly $q$ intersections of each remain. The signs specify the two distinct colors of the north edges. This proves the subsequence claim.

Also, in the row there are at most $r$ arcs of this pair connecting two bottom inputs. For this bound, orient the pair by the color difference. Every such arc uses two bottom edges of opposite signs in a single cycle. Delete these two intersections from the signed count of that cycle. All such deletions can be made together, since each edge belongs to at most one of the arcs for the chosen pair. The sum of the absolute intersection counts of the two essential cycles remains $2q$. There were only $2(q+r)$ inputs of the pair. This proves the bound even when some of the arcs belong to an essential cycle.

Compress $s$ by replacing each maximal cyclic constant run by one letter. Let $m$ be the length of the compressed word and let $T$ count its letters with two distinct neighboring letters. The sum over the three pairs of the numbers of cyclic color changes in the respective projected words is $m+T$. Indeed the adjacencies of distinct letters in the compressed word give $m$ changes. Each skipped run of the third letter gives one more change exactly when its neighbors differ. Since deleting letters cannot increase the cyclic number of changes, the subsequences give
$$
                  m+T\ge 6q,\qquad T\ge3(q-r).
$$

Partition the sites into maximal runs of constant horizontal input $h_i$. There is a change since all three colors occur in $s$. Call such a run good if all its vertical inputs equal the preceding horizontal color, and bad otherwise. Let $B$ be the number of bad runs. Each bad run forces a bottom-to-bottom arc by the same argument as for $r=0$. If the incoming horizontal color changes from $B_0$ to $A$ just before the run, the arc starts at the vertical input $A$ at that change and reaches the first input in the run differing from $B_0$. The arcs so obtained are distinct since the starting change and the east edge used immediately after it are determined by the arc. More explicitly, these arcs use horizontal edges in disjoint runs of constant horizontal color. Hence $B\le3r$.

The last vertical input within each horizontal run is the horizontal color of the next run. Therefore it differs from the first vertical input of the next run, and compression of the vertical word can be done separately in each run. A bad run compresses to an alternating word in at most two colors, so only its first and last letters can count toward $T$. A good run compresses to a single letter, which counts toward $T$ only if the next run is bad. Indeed its predecessor in the compressed word is the horizontal color on the good run and the first vertical letter on a following good run would be this same color. Consequently
$$
                      3(q-r)\le T\le3B\le9r ,
$$
contradicting $4r<q$. This proves (6) and (5) in this extra range. The equality case $q=4r>0$ follows by analyzing equality throughout these estimates, see [the endpoint argument](equality.md).

The stronger inequality (6) need not survive arbitrary residual counts. For example take $(W,c,d)=(9,4,1)$, with $(p,q)=(-1,2)$ and the line through $(-1,3)$. One finds $(C_{111},C_{210},C_{300})=(132,54,18)$. See the routine `limitation` in [the independent checks](structure.py). It tries every incoming vertical word of the desired content and all three initial horizontal colors. The twisted closure fixes the output, so the row is then forced. The $e_3$ coefficient is still $24$. This example rules out extending (6) indiscriminately.

### Four units with zero residual count

When $n=4$ and $0<6r\le q$ see [the positive-residue proof](four.md). Here we take $r=0$.

For $n=4$ the coefficients of $e_1^4,e_1^2 e_2,e_2^2,e_1e_3$ in that order are
$$
 C_{400},\quad C_{310}-4C_{400},\quad
 C_{220}-2C_{310}+2C_{400},\quad
 C_{211}-2C_{220}-C_{310}+4C_{400}.
$$
By (3) and (4), $C_{310}=4C_{400}$ and $C_{220}\ge6C_{400}$. Finally $C_{211}\ge2C_{220}$ by (2). This proves the assertion for $n=4$.

## 4. Widths five and six

For $W\le6$ and $q\ge2$, the only case with $n\ge3$ is $W=6,q=2,r=0$, handled above. It remains to consider $q=1$ and $W=5,6$. In this part $u=c+Wp$ is an integer with $u\equiv d\pmod3$, since the line contains the centroid. Conversely these allowed integers give $c=u\bmod W$ and integer horizontal coordinates
$$
 a_b=(d-u)/3+((u-c)/W)b.
$$
Write $z=\binom d{d/2}$ if $2u=-d$, and zero otherwise.

For width five, (3) and (4) give $C_{500}=z,C_{410}=5z,C_{320}=10z$. Multiplication in the elementary basis gives
$$
 P=z e_1^5+(C_{311}-20z)e_1^2e_3+
                   (C_{221}-2C_{311}+10z)e_2e_3 .
$$
The middle coefficient is nonnegative by $C_{311}\ge2C_{320}$ from (2). The last coefficient only needs checking for $-5d\le4u\le d$, since otherwise $E_3<0$ or $S_3<0$ and $C_{311}=0$.

For width six we have $C_{600}=z,C_{510}=6z,C_{420}=15z$. Put
$$
 m=(2d+u)/3,\qquad g=\gcd(6,m+u),\qquad A=C_{330}.
$$
For $-2d\le u\le d$ and $g$ even, $A=\binom d m\binom g{g/2}$, including $2u=-d$. Otherwise $A=0$. The expansion now reads
$$
\begin{aligned}
 P={}&z e_1^6+(A-20z)e_2^3+(C_{411}-30z)e_1^3e_3\\
    &+(C_{321}-3A-3C_{411}+90z)e_1 e_2 e_3\\
    &+(C_{222}-3C_{321}+3A+3C_{411}-60z)e_3^2 .
\end{aligned}                                                     \tag{7}
$$
Here $A\ge20z$, and (2) gives $C_{411}\ge2 C_{420}=30z$ and $C_{321}\ge3A$. Thus the fourth coefficient only needs checking for $-d\le u\le0$ by the feasibility of $E_4,S_4$. The last only needs checking for $-2d\le u\le d$ by the feasibility of $E_3,S_3$.

These are precisely the following three lower bounds. Impose $u\equiv d\bmod3$ in each interval.
 
| count | interval $I_v(d)$ | required lower bound |
| --- | --- | --- |
| $C_{221}$ | $-5d/4\le u\le d/4$ | $2C_{311}-10z$ |
| $C_{321}$ | $-d\le u\le0$ | $3(A+C_{411})-90z$ |
| $C_{222}$ | $-2d\le u\le d$ | $3(C_{321}-A-C_{411})+60z$ |

## 5. An exact finite criterion for every height and twist

For a triple $v$ of vertical counts use the row transfer in Section 2 on the words with content $v$. Write $T_v$ for the integer matrix counting transitions with columns for inputs. For a particular input word $s$ define $N_v(d,u;s)$ as the number of $d$-row paths from $s$ to $L^{-u}s$ with the east counts (1). In this notation $C_v(d,u)=\sum_s N_v(d,u;s)$ and it is invariant under rotating the chosen seam, since (1) counts *all* east edges. More precisely $N_v(d,u;L^j s)=N_v(d,u;s)$.

The main property is
$$
 N_v(d_1+d_2,u_1+u_2;s)\ge
               N_v(d_1,u_1;s)N_v(d_2,u_2;s).                    \tag{8}
$$
Rotate the second path by $L^{-u_1}$ and concatenate. The endpoints match, and the counts in (1) add. Cutting at the prescribed height recovers the two paths. This is why the choice of the **same starting word** for both factors is important.

First obtain count upper bounds. If $x=T_v^j\mathbf 1$ is positive and $T_v x\le R x$, the vector $x$ is rotation invariant by the row rule. Therefore
$$
 (T_v^d)_{L^{-u}s,s} x_s\le (T_v^d x)_{L^{-u}s}
                 \le R^d x_s.
$$
Dropping the restriction on east counts gives $C_v(d,u)\le |\mathcal S_v| R^d$, with $\mathcal S_v$ the words of content $v$. Here are the three finite tests.

| $v$ | $j$ | $R$ | number of words |
| --- | --- | --- | --- |
| 311 | 2 | $21/4$ | 20 |
| 411 | 4 | $11/2$ | 30 |
| 321 | 2 | $8$ | 60 |

For lower bounds use the following parameters.

| $v$ | $R$ | $k$ | $d_0$ | $B$ |
| --- | --- | --- | --- | --- |
| 221 | $21/4$ | 48 | 40 | 40 |
| 321 | $11/2$ | 60 | 48 | 150 |
| 222 | $8$ | 27 | 24 | 180 |

In each row of this table the certificate below verifies
$$
 \begin{aligned}
 N_v(k,w;s)&\ge R^k &&(w\in I_v(k),\ s\in\mathcal S_v),\\
 C_v(d,u)&\ge B R^d &&(d_0\le d<d_0+k,\ u\in I_v(d)).
 \end{aligned}                                                    \tag{9}
$$
To extend the second inequality by induction to all $d\ge d_0$, let $d\ge d_0+k$. Each $u\in I_v(d)$ is a sum $u'+w$ with $u'\in I_v(d-k)$ and $w\in I_v(k)$. Indeed the two real endpoints of the interval at length $k$ are integers congruent to $k$ modulo three for each chosen $k$. Thus rounding the endpoints to the prescribed residue class at the remaining length and adding the corresponding endpoints at $k$ gives exactly the rounded endpoints at length $d$. The remaining interval is nonempty at these lengths and the sum of two step-three integer intervals has no gaps in its residue class. Apply (8) with the length-$k$ factor estimated separately for every $s$, then sum over $s$. This proves the induction.

For row 221 the lower bound dominates $2C_{311}$. For row 321 use $A\le 20\cdot 2^d$ by Section 2 to get $3(A+C_{411})\le150(11/2)^d$. For row 222 the right side in Section 4 is at most $3C_{321}$ because $A\ge20z$. Hence (9) suffices. The finitely many $1\le d<d_0$ are checked directly against the required bounds in Section 4.

## 6. Exact arithmetic and reproducibility

For the computation only, use colors $0,1,2$ in the order of the displayed triple. Weight a row by the variable of its initial horizontal color $h_0$. Each complete path gives a monomial recording the three seam counts $n_i$. For each color put $M_i(s)=\sum_{j:s_j=i} j$. The row rule, multiplied by the column index and summed, gives
$$
 M_i(t)-M_i(s)=\#\{\text{east edges of color }i\text{ in this row}\}
                         -W{\bf1}_{h_0=i}.
$$
For $t=L^{-u}s$ at the end of the full path, $M_i(t)-M_i(s)=c b_i-W\#\{j<c:t_j=i\}$. Thus the desired seam counts are
$$
             n_i=(d-u)/3+((u-c)/W)b_i+\#\{j<c:t_j=i\}.           \tag{10}
$$
They sum to $d$. Negative entries give zero.

The certificate uses only standard-library Python with assertions enabled. For all lengths through $D$, substitute $Y,Y^{D+1},1$ for the three seam variables, where $Y=2^{\mathrm{bits}}$ is strictly greater than the maximum row sum of $T_v$ raised to $D$. No carry is possible because each count is bounded by the corresponding total number of paths to an endpoint, at most that row-sum power. The first two counts are at most $D$ and the total degree is fixed at each step, so each required coefficient is an independent digit. The calculation uses only integers. Rotation orbits of inputs reduce the workload without a quotient of the transfer itself.

Run `python -B thin.py` using [the certificate](thin.py). Its [output](thin_output.txt) records all tests.

The upper slacks are the minimum entries of $p x-qT_vx$ for $R=p/q$ in the certificate. The three minima in the next lines are for the first test of (9) on all listed block parameters and all rotation representatives. The starting counts and direct counts are the numbers of pairs $(d,u)$ tested, independently of the number of orientations or starting words. This completes the proof.
