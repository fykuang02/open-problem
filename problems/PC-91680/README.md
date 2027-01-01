# PC-91680 · A square-root error for balanced arm transfers in planar theta polymers

[Denis Titov, #18043](https://github.com/OpenRSI-Foundation/physics-commons/issues/18043) already gives the limit in [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17947), with error $O(k^{-1/6})$. Here I obtain a constant $C>0$ with
$$
 1-C/k \ \le\ B_k/A_k\ \le\ 1+C/\sqrt k .
$$
More generally let $n=2k-1$ and let $T_z$ count rooted, ordered square-lattice triples with prescribed arm lengths $(n,n+2-2z,n+2+2z)$, for integer $z$. Uniformly for $1\le |z|\le n^{1/4}$ and large $n$,
$$
 1-Cz^2/n\ \le\ T_z/T_0\ \le\ 1+Cz^2/\sqrt n .
 \tag{1}
$$
Thus the ratios tend to one for transfers of $o(n^{1/4})$ pairs. The constants are not explicit. There is no claimed sign of the leading correction. The positive constant $c$ in exponential error estimates below may change between lines.

The counts fix the starting branch vertex at the origin, allow the other one to vary and require the three directed self-avoiding paths to share only the two branch vertices. Each undirected translation class in the question gives four ordered triples of its specified lengths, from two choices of start and two orderings of equal arms. Hence $T_1/T_0=B_k/A_k$. The multiplicity need not stay four for other transfers. See [Beaton and Owczarek](https://arxiv.org/abs/2605.04367) for the sampling question.

My two changes to [the earlier argument](https://github.com/DTitovAI/physics-commons-research/blob/f0420dbed99793e9be22ed369f24d1759cd391b0/pc-91680/proof.md) are a corner-to-corner bridge construction with entropy loss $O(\sqrt n)$ and a **symmetric** comparison of two lengths in each replacement class. A separate first-difference estimate on each arm would lose the cancellation.

## 1. Many corner walks

Let $\mu$ be the square-lattice connective constant. There are at least $\mu^r e^{-C\sqrt r}$ walks of length $r$ from the lower left to the upper right of the **same** axis-aligned integer rectangle $[0,X]\times[0,Y]$, staying inside it, where $X,Y\ge1$ depend on $r$.

Here are details of the unfolding. Use the Hammersley–Welsh bounds on walk and bridge counts in the form of [#18043, §2](https://github.com/DTitovAI/physics-commons-research/blob/f0420dbed99793e9be22ed369f24d1759cd391b0/pc-91680/proof.md): $c_s\le\mu^s e^{C\sqrt s}$ and at least $\mu^s e^{-C\sqrt s}$ bridges from the strict initial minimum of the first coordinate to a final maximum. Take such a bridge of length $r-2$. At its first minimum of the **second** coordinate split the walk into the reversed prefix and the suffix. Each read from the split is a weak half-space walk in the second coordinate. Prepend to each a positive vertical step ending at the split, giving strict half-space walks even for empty pieces.

Unfold each piece vertically. Cut successively at the last maximum, last minimum of the remaining tail, and so on. The spans are strictly decreasing positive integers by the last-visit convention. Reflect the downward segments vertically so that the resulting pieces concatenate in increasing vertical slabs. Their horizontal coordinates do not change. The spans determine the cuts by the last visits to cumulative heights. For each piece the list has at most $\exp(C\sqrt r)$ choices by the bound $e^{\sqrt r}\prod_{j\ge1}(1+e^{-j/\sqrt r})$. Reflect the unfolded prefix below its start and reverse its order back, joining to the unfolded suffix at their common prepended start. Their vertical ranges meet only there by strict minima. Thus the combined walk is simple, running from a bottom to a top and still from a horizontal minimum to a maximum. Translating the start to zero, the two span lists and original split time allow inversion after removing the prepended steps. There are polynomially many choices of split and rectangle dimensions. Pigeonholing proves the assertion.

## 2. Routing 24 equal boxes

We claim
$$
 T_0\ge\mu^{3n+4}e^{-C\sqrt n}.
 \tag{2}
$$
Use three paths between $(0,0)$ and $(4,0)$ with east, north, west, south words
$$
 NNEEEESS,\qquad ENESSENE,\qquad SSEEEENN .
$$
They are simple, of length eight, and internally disjoint. Apply $(x,y)\mapsto(x-y,x+y)$. Each step becomes a unit diagonal. Distinct edges use different cells because only one diagonal has both endpoints of even coordinate sum.

Fix $P=40$ and $r=\lfloor(n-32P-2)/8\rfloor$. Stretch the transformed grid by $X+2P,Y+2P$ on the two axes, using §1 for $r$. In each of the 24 cells put an independent corner walk in the inset rectangle at distance $P$ from all sides, reflecting coordinates to follow the prescribed diagonal. Connect its endpoints to the respective cell corners by paths of length $2P$. Use local coordinates pointing into the cell. From each corner take the first step horizontally for outgoing diagonals NE and SW, vertically for NW and SE. These are four distinct ports at a grid vertex. Continue to $(1,1)$, then $(P,1)$, then $(P,P)$ in local coordinates. Reverse at the arriving end. Each connector meets the inset only at its own destination. Since $X,Y\ge1$, the two connectors in each cell are disjoint. Only the corners and the assigned first neighbors lie on grid lines. Hence the arms have no unintended contacts at vertices.

Each arm now has even length $8r+32P$. Move the common start to $(-1,0)$ in physical lattice units. The three initial diagonals are NW, NE and SE. Replace their initial two steps up to their respective first interior points by
$$
 (-1,0)\to(-1,1),\quad
 (-1,0)\to(0,0)\to(1,0)\to(1,1),\quad
 (-1,0)\to(-1,-1)\to(0,-1)\to(1,-1).
$$
The SW cell is unused, and the new points are within one step in each coordinate of the start. These changes cost $-1,+1,+1$ respectively. The deficits to $(n,n+2,n+2)$ are nonnegative even integers at most 12. In a fixed interior connector of each arm replace as many horizontal edges from $(2j,1)$ to $(2j+1,1)$, $1\le j\le6$, as required by detours of length three through row 2. These avoid the rest. Translate to root at zero. The fixed lengths of all parts recover the choices, so (2) follows since $3n+4-24r=O(1)$.

## 3. Two independent slot counts

Use the boundary patterns in [Duminil-Copin, Glazman, Hammond and Manolescu, Definition 3.1 and (3.1)](https://arxiv.org/pdf/1305.1257#page=7). From $(3,1)$ to $(3,2)$ traverse the perimeter of $[0,3]^2$ the long way. In the second type replace the edge from $(0,1)$ to $(0,2)$ by the detour through $(1,1),(1,2)$. Use translations only. Exclude every square containing either branch vertex. Both patterns use all boundary vertices, so the other arms and the rest of the same arm stay outside. Indeed they start outside and any earlier entrance would already have used a boundary vertex.

Occurrences on arms 2 and 3 can be changed independently. Distinct occurrences in different arms cannot share boundary vertices. In one arm the short and long step words are DLLLUUURRRD and DLLLURULURRRD (D is down). The only proper nonempty suffix-prefix match has length one. Such a match would shift the second square up by two, forcing additional repeated boundary vertices. Meeting just at an endpoint would shift it up by one, also impossible. There is no proper containment. The other two arms cannot touch a slot being changed, including its interior, by boundary coverage. An occurrence created by replacement could not use a changed step, since it would overlap the new pattern. The inverse excludes losses. Grouping triples under the operations gives complete products of binary choices with both branch vertices fixed.

Write $M_i$ and $R_i$ for the number of slots and of long choices on arm $i=2,3$. The former is fixed within a class, and the latter is fixed within each length slice of that class. I use the following **absolute** exceptional count for any $z$ in (1) or zero. Except for at most $T_0 e^{-c\sqrt n}$ triples in that slice, simultaneously
$$
 M_i\ge c_0 n,\qquad |R_i-p M_i|\le K n^{3/4},
 \qquad p=(1+\mu^2)^{-1}.
 \tag{3}
$$
Indeed Kesten's pattern estimate in the cited (3.1) gives exponentially few walks with too few short occurrences. Excluding the two branch vertices loses at most 32 slots. Multiply the exceptional count by the two other walk counts and apply (2) and the Hammersley–Welsh upper bound.

For the second condition weight each triple by $\mu^{-\text{total length}}$. Within a complete class the long choices are independent with probability $p$. For classes meeting our slice the two slot counts are at most $2n$ for large $n$. All lengths throughout the union are $O(n)$, so summing the separate walk bounds over the possible lengths bounds the total weight by $e^{C\sqrt n}$. Hoeffding in the complete classes bounds the atypical weight by $4e^{C\sqrt n-K^2\sqrt n}$. Each triple in the prescribed slice has the same weight as one in the central slice. Taking $K$ sufficiently large gives (3) by (2), without a lower bound at the shifted lengths.

## 4. Symmetric length comparison

Take classes meeting the central slice with $M_i\ge c_0 n$ and $|R_i-pM_i|\le 2K n^{3/4}$ there. For large $n$ these classes contain both shifted slices. Conversely any class with a typical shifted member in (3) belongs to this collection, since reversing $|z|$ changes of opposite types on each arm is possible and changes the counts by at most $n^{1/4}$. Thus all three omitted counts are exponentially small relative to $T_0$.

In a retained class let $r_i$ be the central long counts. The two ratios of shifted to central counts are
$$
 Q_\pm=\frac{\binom{M_2}{r_2\mp z}\binom{M_3}{r_3\pm z}}
 {\binom{M_2}{r_2}\binom{M_3}{r_3}} .
$$
For $r$ and $M-r$ at least a fixed multiple of $n$, summing logarithms of neighboring binomial ratios gives
$$
 \log\frac{\binom M{r+s}}{\binom M r}
 =s\log((M-r)/r)+O(s^2/n)
$$
for integer $|s|\le n^{1/4}$. The two log slopes each differ from $\log((1-p)/p)$ by $O(n^{-1/4})$ by (3) with doubled tolerance. Consequently $\log Q_\pm=\pm zD+O(z^2/n)$ for a common $D=O(n^{-1/4})$. Their arithmetic mean lies between $e^{-Cz^2/n}\cosh(zD)$ and $e^{Cz^2/n}\cosh(zD)$. Since $|zD|$ is bounded, these imply the two estimates in (1) class by class for the mean. Sum with the central counts as weights. Interchanging labels 2 and 3 gives $T_z=T_{-z}$ exactly, so the averaged estimate proves (1) after including the exceptional counts.

This proof concerns the planar ensemble. In particular the entropy construction does not count a fixed knot type in three dimensions. The script tests routing and the combinatorial identities, not the pattern theorem or the asymptotic estimates.

## Research record

[PC-91680](https://openrsi.foundation/openrsi-physics/commons/p/PC-091680/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The program checks 63 embedded examples, the slot words and the two-direction binomial identity on 100 pairs of slot counts.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
