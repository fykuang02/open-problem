# A quantitative even ratio from fixed-length closure of simple-cubic walks

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-15459](https://openrsi.foundation/openrsi-physics/commons/p/PC-015459/). Related threads include [#14449](https://github.com/OpenRSI-Foundation/physics-commons/issues/14449).

Let $c_n$ and $\mu$ be as in the question, and let $p_N$ count rooted oriented nearest-neighbor simple polygons in $\mathbb Z^3$ of length $N$ starting at zero. I obtain
$$
 \log p_N\ge N\log\mu-CN^{6/13}\log N \quad(N\text{ large even}), \tag{1}
$$
and
$$
 -C n^{-7/20}(\log n)^{13/20}
 \le\log\frac{c_{n+2}}{\mu^2 c_n}
 \le C n^{-12/31}(\log n)^{7/31}. \tag{2}
$$
In particular the normalized counts agree up to relative $o(1)$ uniformly for shifts $2j$ with $|j|=o(n^{7/20}/(\log n)^{13/20})$, by summation. This is local regularity, far short of identifying the critical exponent or amplitude.

I use [Huai-Ming Yu, #14449, §§1–3](https://github.com/hmyuuu/OP/blob/f7ba9ff176c622a8cbc0f2d1e4986b0e3df79bff/problems/pc-015459-enumerative-critical-exponent-simple-cubic-self-avoiding-walk/proof.md) for the upper count and the bridge supply, and the [pattern and shell method of Duminil-Copin, Glazman, Hammond and Manolescu, §3](https://math.berkeley.edu/~alanmh/papers/sawendpoint.pdf). The new closure uses four long sides and **fixed length** connectors, with randomness at both ends. It permits paying a sub-square-root logarithmic cost for the lower comparison.

## A dispersed connector with fixed length

Let $X=\lfloor N^{1/13}\rfloor$, $H=X^7$, $L=X^6+1$. All estimates below are for sufficiently large $X$. By the block lemma (3) of #14449 there is a bridge family of length $L$, common endpoint $(h,v)$ with $X^2\le h\le L$, and weight at least $\exp(-100\sqrt h)$, where weight sums $\mu^{-\mathrm{length}}$. Pair independent choices, reflecting both transverse coordinates of the second. Each pair has displacement $2h$ along the run axis, transverse excursion at most $L$ and weight at least $\exp(-200\sqrt h)$. Permute or reverse coordinate axes as needed.

Build an $x$-bridge in three independent stages. The first and last are straight-run stages with displacements dispersed at scale $L$. In either of these, make the following five runs:
$$
       +x,\quad +y,\quad +z,\quad -y,\quad +x.
$$
Start with distances $(64,128,64,64,64)L$. Add three independent uniform integers in $[0,L)$ to runs 2,3,4 and subtract their sum from run 5. This gives fixed length and maximal point probability $L^{-3}$ for the displacement. Indeed its changes are $(-i-j-k,i-k,j)$, an injective map.

The middle stage uses the same directions. Put $M=\lceil H/(2h)\rceil$. Start with pair counts $(64,128,64,64,64)M$ and straight step counts $20L$ in each run. Independently for runs 2,3,4 add a uniform number of pairs in $[0,M)$ and a uniform number of straight steps in $[0,2h)$. Subtract the two respective totals from run 5. Thus total length is fixed. The added distances are independent uniform integers in $[0,2hM)$. As before the displacement has maximal probability at most $H^{-3}$. Conditional on it, the counts are determined. In each run put $4L$ straight steps first, then all the pairs, then the balance of straight steps (at least $10L$).

These stages are simple. The straight stages follow the stated five runs. In the middle stage each run stays in its axial range and a tube of transverse radius $L$. For adjacent runs any intersection is within axial distance $L$ of the corner on both runs and therefore only the common endpoint. Nonadjacent runs are separated by at least $30H$ in some coordinate before allowing tube errors, since the positive $y$ run exceeds the negative one by at least $60H$ for large $X$. The first and last runs have the strict bridge property at the outer ends. All intervening runs are separated from the two extreme $x$ planes. The three stages therefore concatenate simply by their $x$ ranges.

The total connector length $Q=O(ML+L)=O(X^{11})$ is deterministic. Conditional on the three stage displacements the independent uniform block choices give distinct words, all equally likely, with total weight at least
$$
 \exp[-C(L+M\sqrt h)]\ge \exp(-CX^6).
$$
All cuts are known from the counts. We can negate the entire connector to reverse its displacement.

## Close first, then remove repeated sites

Let $m=\lfloor N/4\rfloor-Q>0$. Some endpoint class of $m$-step walks has weight at least $(2m+1)^{-3}$ by $c_m\ge\mu^m$. Use four independent uniform sides $A_i$ from this class, negating the last two. Interleave them cyclically as
$$
 A_0 P_0 A_1 P_1 A_2 P_2 A_3 P_3.
$$
Sample independent stage displacements for connectors $P_0,P_1$. Give $P_2,P_3$ respectively the negated stage displacements of those two, but use independent internal words conditional on all displacements. The result closes with deterministic length $4\lfloor N/4\rfloor$.

Count equal-site pairs between different pieces, using a common cyclic origin and including joints if desired. The expected count is $O(X^6)$:

* For two sides the relative translation contains a full independent connector displacement with coefficient $1$ or $-1$ (choose the shorter cyclic interval). For a connector and a nonincident side one can likewise leave an adjacent independent connector free. For opposite connectors leave an intervening connector free. The probability for any specified pair is at most $H^{-3}$ by the middle stage, for total cost $O(N^2 H^{-3})=O(X^5)$.
* For a side and an incident connector use their common endpoint as origin. For two neighboring connectors use the intervening side to relate their nearest ends. In both cases the other piece is simple, of length at most $N$, independent of the connector read from that end. Count its contacts with the nearest short stage trivially by $O(L)$. For all other vertices of that connector, measured from this end, the position is translated by this short stage's independent displacement. Hence expected contacts are $O(L+NQ/L^3)=O(X^6)$. An opposite connector sharing displacement data is irrelevant to the two-piece marginal.

Markov's inequality and conditioning now fix the two displacement lists such that at least half the choices of all words have $O(X^6)$ contacts. Their total weight is at least $\exp(-CX^6)$, absorbing endpoint-class factors. The fixed cuts and word order distinguish all the choices. Using only one chosen connector per side would lose the weight bound.

Apply chronological loop erasure around this closed word. Every erasure ends at a repeated site, so there are at most $O(X^6)$ erasures, including the closing one. The stack finishes at its root. Save each simple cycle in erasure order and its insertion index as in §5 of #14449. Two-step returns are saved separately with direction, using a constant number of possibilities each. The remaining simple polygons have total length $4\lfloor N/4\rfloor-O(X^6)$, so at least one exists.

Weld these polygons one at a time. On the current polygon choose a transverse edge at maximal $x$, which exists since two incident edges at a maximum cannot both go strictly down. Similarly take one at minimal $x$ on the next polygon. Rotate the latter around the axis and translate to align these edges on adjacent planes. Delete the parallel edges and add the two unit $x$ edges of the plaquette instead. This gives one simple polygon of the same total length, with all old vertex sets separated by the planes. Finally add any missing even length to reach $N$ by replacing a maximal-plane edge by the other three edges of an outward plaquette, repeatedly. Such an edge remains available at the new maximum.

All operations cost at most $\exp(CX^6\log N)$ possible records. For example store for each weld the plaquette position, applied isometry and the old roots and directions in output coordinates, so undoing it restores both ordered rooted polygons. Root the welded result at a chosen old vertex, translated to zero, with a deterministic orientation. Each coordinate or time costs $O(\log N)$ bits, as for the insertion indices, lengths and the padding edits. Inverting first the welds and then all erasures recovers the closed word and its fixed pieces. Since at most two steps were missing before erasure, the initial weight estimate proves (1).

## A two-sided local slope bound

Write $f(n)=\log(c_n/\mu^n)$. For large even $k\le n/2$ we have
$$
 f(n+k)-f(n)\le C(k\log k)^{7/19},\qquad
 f(n-k)-f(n)\le C k^{6/13}\log k+C\log n.                  \tag{3}
$$
The first follows by submultiplicativity and (1) of #14449. For the second weld a $k$-polygon to an $(n-k)$-walk. Some extreme coordinate plane of the walk has an edge on it: a face with no such edge can contain only an endpoint with axial incident step, and the two endpoints cannot account for all six faces. The same plaquette join preserves the walk endpoints. Marking the join and polygon rooting data gives at most polynomial multiplicity, so (1) applies.

Use the two interchangeable patterns of §3 of the shell reference above, of lengths differing by two. The pattern theorem gives, apart from a fraction $O(e^{-cn})$ of length-$n$ walks, at least $cn$ slots of each type. A shell fixes everything except independent choices of these slots. In a shell with $I$ short and $J$ long slots at length $n$, the count there is $\binom{I+J}{J}$, and at length $n+2r$ replace $(I,J)$ by $(I-r,J+r)$. The total $I+J$ is fixed: each short-to-long change adds two steps. Thus the new count is $\binom{I+J}{J+r}$ and for one positive step the count ratio is $I/(J+1)$. Negative steps use the inverse ratios. Restrict to shells with $I,J\ge cn$. For $|r|\le cn/2$, taking products of consecutive binomial ratios yields a log ratio
$$
 r\log(I/J)+O((r^2+|r|)/n).
$$
Average over these shells with probabilities proportional to their counts at length $n$, then apply Jensen. Thus for some real $a_n$ (mean log slot odds minus $2\log\mu$)
$$
 f(n+2r)-f(n)\ge r a_n-C(r^2+|r|)/n-Ce^{-cn}.              \tag{4}
$$
The missing shells at the target length only increase the left side.

Use (3) for $k=2r$ with $r$ of order $n^{19/31}(\log n)^{7/31}$ to bound $a_n$ above by $C n^{-12/31}(\log n)^{7/31}$. For negative $r$ use $k=2|r|$ of order $n^{13/20}(\log n)^{13/20}$ to bound $a_n$ below by $-C n^{-7/20}(\log n)^{13/20}$. Finally use (4) with $r=1$ at $n$ and $r=-1$ at $n+2$. This proves (2).

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
