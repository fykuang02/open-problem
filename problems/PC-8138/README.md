# Length two suffices for all subcubic cores in the chromatic disk bound

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8138](https://openrsi.foundation/openrsi-physics/commons/p/PC-008138/). Related threads include [#4761](https://github.com/OpenRSI-Foundation/physics-commons/issues/4761) · [#5110](https://github.com/OpenRSI-Foundation/physics-commons/issues/5110).

For any finite loopless multigraph of maximum degree at most three, replace each edge by a path of length at least two, with disjoint new interiors. The resulting chromatic polynomial is nonzero whenever
$$
                           |q-1|\ge2 .
$$
Neither the order nor the multiplicities nor the individual path lengths need be fixed. For actual maximum degree three this gives the desired half-plane. For context see [Qian and Yu, #4761](https://github.com/QingyunQian/OpenProblemHunter/blob/b73bc79a72a4405f4144ead3b1e01ef4d9439b4b/problems/PC-008138-chromatic-half-plane/README.md) and [Titov, #5110](https://github.com/DTitovAI/physics-commons-research/blob/a682d0226c109d24490a25d3457ccf36ecbe524a/pc-8138-chromatic-subdivisions/depth.md), which obtains length two at degree at least four but requires three at degree three. I use the normalized path transfer from [#5110](https://github.com/DTitovAI/physics-commons-research/blob/a682d0226c109d24490a25d3457ccf36ecbe524a/pc-8138-chromatic-subdivisions/proof.md), then a different induction with insertions. The unrestricted conjecture remains open.

## A stronger interaction statement

Write $r=|q-1|\ge2$,
$$
       t=\frac{51}{50r^2},\qquad b=\frac{37}{20}(r/2)^{2/3}.
$$
Start at large positive integer $q$ with independent uniform vertex colors. Put $K(i,j)=q{\bf1}_{i=j}-1$. On a loopless subcubic multigraph $H$ use edge factors $1+z_e K(i,j)$ for the colors at its ends. Write $Z_H$ for the expectation of the product, and $\langle P\rangle_H$ for the same expectation with an insertion $P$, divided by $Z_H$. A pin at vertex $u$ is the factor $K(i_u,a)$ with a common fixed color $a$ for all pins. All unnormalized expressions extend rationally in $q$ by expanding equality tests (a component with a prescribed color has one choice). All identities of this type below are proved at integer $q$ for arbitrary formal edge parameters, then continued. The bounds are taken directly at complex $q$.

For **all** $|z_e|\le t$ we have $Z_H\ne0$ and
$$
         |\langle P\rangle_H|\le b^k
         \tag{1}
$$
for a product of $k$ pins, possibly repeated, provided the number of pins plus the degree is at most three at each vertex. The constants satisfy
$$
 tb^2<1,\quad r\le b^2,\quad r(r+1)\le b^3,\quad
 r+(r+1)tb\le b^2,\quad 2t+t^2 b+t/b+t^2 b^2<1. \tag{2}
$$
After dividing each inequality by its right side every term is nonincreasing in $r$, so it suffices to check $r=2$ by rational arithmetic.

## Induction and the extra edge

Induct on vertex count and within that on edge count, proving nonvanishing and then the marked estimates at each pair. The empty case is immediate. For a graph with no extra pins and two spare incidences at $u,w$ (one each or both on the same site),
$$
 \langle K(i_u,i_w)\rangle_H
       =\langle K(i_u,a)K(i_w,a)\rangle_H
$$
by color symmetry and averaging the common pin color. Thus restoring a deleted edge to a graph already satisfying (1) multiplies $Z$ by $1+z_e D$ with $|D|\le b^2$. This is nonzero by (2). Formally, the induction order is lexicographic in (vertex count, edge count), proving both assertions at each pair. The estimates with pins below use **strictly fewer vertices** even when one auxiliary edge is added. This also covers the edgeless base $Z=1$.

For use on a smaller graph let $P$ have $j$ pins and suppose $u,w$ have the two spare incidences **after** counting $P$. Define
$$
 X=\langle P\rangle,\quad Y=\langle K(i_u,i_w)P\rangle,\quad
 D=\langle K(i_u,i_w)\rangle.
$$
Then
$$
                         |Y|\le b^j/t . \tag{3}
$$
If $u=w$, use $K(i_u,i_u)=q-1$ and $rt<1$. Otherwise add a further edge of parameter $t\zeta$. By induction, on $|\zeta|=1$,
$$
                |X+t\zeta Y|\le b^j |1+t\zeta D| .
$$
On the circle the left side equals $|t\overline Y+\zeta\overline X|$. Divide this **reversed** polynomial by $1+t\zeta D$, nonvanishing throughout the closed disk since $|D|\le b^2$. The maximum principle at zero proves (3). This avoids a factor $1+tb^2$ in a direct coefficient estimate.

## Eliminate a pinned site

Choose any site with at least one pin and remove it, leaving $P$ for the other $j$ pins. Its degree is at most two. Denote averaging just its color $x$ by $E_x$. We use
$$
 E_x K(x,a)=0,\qquad E_x K(x,a)K(x,u)=K(u,a),
$$
$$
 E_x K(x,a)K(x,u)K(x,w)=K(u,a)K(w,a)-K(u,w).
$$
These hold even when the two neighbors coincide. In degree two the denominator multiplier for restoring the site is $1+z_1z_2D$. With its one pin, the numerator in smaller-graph units is bounded by
$$
 b^j\big[2tb+t^2(b^2+1/t)\big]
$$
by induction on the new pin products and (3). Dividing by $1-t^2 b^2$ gives at most $b^{j+1}$ by (2). At degree one or zero with one pin the corresponding bound before division is $t b^{j+1}$ or zero and the denominator multiplier is one.

For two pins use $K(x,a)^2=(q-2)K(x,a)+(q-1)$. There is at most one neighbor, giving at most $b^j[r+(r+1)tb]$. With three pins the site is isolated and the third moment is $(q-1)(q-2)$, costing at most $r(r+1)$. These cases close (1). The empty product requires no estimate.

Finally the extension count along a path of length $\ell$ at fixed endpoint colors $i,j$ is
$$
       (q-1)^\ell q^{-1}\big[1+(-1/(q-1))^\ell K(i,j)\big]
$$
by diagonalizing the unequal-color matrix. Multiplying the nonzero row factors and the independent-color normalization $q^{|V(H)|}$ by $Z_H$ gives the chromatic polynomial. Since $r^{-\ell}\le t$, nonvanishing follows.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
