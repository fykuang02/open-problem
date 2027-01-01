# Four-dimensional walk displacement and a shorter contour cutoff

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-10876](https://openrsi.foundation/openrsi-physics/commons/p/PC-010876/). Related threads include [#3676](https://github.com/OpenRSI-Foundation/physics-commons/issues/3676) · [#15080](https://github.com/OpenRSI-Foundation/physics-commons/issues/15080) · [#14441](https://github.com/OpenRSI-Foundation/physics-commons/issues/14441) · [#14449](https://github.com/OpenRSI-Foundation/physics-commons/issues/14449).

## Result

In dimension four put $r_n=n^{4/13}\log(n+2)$. For each $0<\gamma<1$ the probability of diameter exceeding $C_\gamma n/\log n$ is at most $\exp(-n^\gamma)$ for large $n$. Hence $R_n(4)=O(n/\log n)$. For every diverging $f_n$, simultaneously over segments of lengths $k\ge r_n f_n$ up to $n$, the diameters are at most $C k/\log(k/r_n)$ with probability tending to one.

The [estimate of #3676](https://github.com/OpenRSI-Foundation/physics-commons/issues/3676) uses log power $\log3/\log(9/2)$, and [my earlier #15080](https://github.com/fykuang02/open-problem/blob/e5fbc9bf9408e2b825cb47ce15e720aa00404038/problems/PC-90001/README.md) uses cutoff $(n\log(n+2))^{1/3}$. I rely on [Yu, #14441, §§2,6,7](https://github.com/hmyuuu/OP/blob/a989da464635fce6ffd5724c73931908c1b0b774/problems/pc-015461-nondegenerate-scaling-limit-3d-strict-self-avoiding-walk/proof.md), stated there for three dimensions, and adapt the paired connectors of [Yu, #14449](https://github.com/hmyuuu/OP/blob/f7ba9ff176c622a8cbc0f2d1e4986b0e3df79bff/problems/pc-015459-enumerative-critical-exponent-simple-cubic-self-avoiding-walk/proof.md). These bounds do not establish the requested powers. For background see [quantitative sub-ballisticity](https://arxiv.org/abs/2610.40520).

## Dimension checks

Write $z=1/\mu$ and $B(v,n)$ for the weight at $z$ of vertical bridges of length $n$ ending at height at least $vn$. Use strict initial minimum and weak final maximum. I apply
$$
 B(v,n)\le \exp[-n/\exp(C/v)]\quad(0<v\le1).                  \tag{1}
$$
Here is why #14441 gives this in four dimensions. In $(x,y,w)$ take $w$ to be a two-component spectator and keep just one transverse span, in $x$. Section 2 uses only the height $y$ for atom factorization and two-list unfolding. Its (4) thus bounds the weight of walks with any one coordinate span at least $b$ by $z^{-2} e^{4\sqrt{n+2}}B(b/(n+2),n+2)$.

In §6 the projections $y,y\pm x$ still have steps in $\{-1,0,1\}$. For a descent in $y+\sigma x$, the map on increments in $(y,x,w)$ is $(a,b,c)\mapsto(-\sigma b,-\sigma a,c)$, preserving the step set and every increment of the opposite diagonal. Disjoint projected ranges still separate pieces. The single-line marks, inverse and small-descent estimate (12) thus operate unchanged. Only two lists are charged when opening the large diagonal descents simultaneously, giving the same $3(1-\delta)$ speed factor in Lemma 5. The exchange $(a,b,c)\mapsto(\sigma b,\sigma a,c)$ on the good diagonal preserves that projection with at most two choices of sign.

Section 7 needs the length, height, centered net increment in $x$ and span in $x$ only. Centering holds by coordinate reflection. Both tails of (13) follow from the same exceptional classes and the §2 span bound, changing constants for $z^{-2}$. The contradiction to (14) uses only the large transverse endpoint from exchange and the one-coordinate maximal inequality. No restriction on $w$ is needed. The tilt and first-atom induction are scalar. Consequently the recursion takes rate denominator $R$ at speed $3(1-\delta)^2v$ to $R'$ at $v$ with
$$
 \log R'\le 3\log R+C[\log(2+\log R)+\delta^{-12}\log(100/(\delta v))].
$$
Starting with speed two and taking $\delta_j=(j+3)^{-2}$ gives speed comparable to $3^{-j}$ and $\log R_j=O(3^j)$ by division and summation as in §7. This yields (1) and does not require the separate turn analysis of §§3–5.

## A three-stage count

I claim $c_n z^n\le\exp(C r_n)$. Write $X=\lceil n^{1/26}\rceil$, $M=X^{18}$. All bounds below concern sufficiently large $n$.

For integer $u$ take $L=u^8+1$. There is a fixed-endpoint bridge class of length $L$ and height $h\ge u^2$ with weight at least $\exp(-C\sqrt h)$. Indeed a length-$(L-1)$ walk has some coordinate span at least $u^2$ by box volume. Use the first coordinate for at least a quarter of walks, split at the last minimum and prepend one positive step to the reversed first arm. Unfold each arm at successive last extrema and concatenate. The two decreasing span lists with combined sum $h$ cost at most $e^{3\sqrt h}$ by the partition bound of #14449 §2. The cut time and endpoint cost only a polynomial in $L\le 2h^4$. Pigeonhole by endpoint using $c_{L-1}z^{L-1}\ge1$ to obtain the class.

Pair independent class members reflecting the transverse coordinates of the second. A pair advances $2h$ within transverse radius $L$. Following #14449 §§3–4 build three successive stages with independent displacements spread over boxes of scales
$$
 s_0=X^8,\quad s_1=\lceil X^{17/2}\rceil,\quad s_2=X^9.
$$
For each scale $s$ take five axial runs in order $1,2,3,4,1$, all positive. The first has distance $16s$, each other distance is independent uniform on integers in $[16s,17s)$. The displacement thus has maximum point probability $s^{-4}$. Stage zero uses only straight runs. Stages one and two use respectively $u=\lceil X^{3/4}\rceil$ and $u=X$. For distance $d$, go straight for $3L$, use $\lfloor(d-6L)/(2h)\rfloor$ independent pairs along the axis, then go straight to finish. Since $L\le s$, the end stretch is at least $3L$. Consecutive tubes can meet only within $L$ along each axis of the corner, where the path is straight. Nonconsecutive runs have a separating coordinate with gap at least $16s-2L$. The stages therefore concatenate as a simple first-coordinate bridge.

Conditionally on the distances all choices are equiprobable and recoverable by their cuts. The cost in negative log weight per noninitial stage is $O(L+s/\sqrt h)=O(L+s/u)$, and its length is $O(su^6)$. The total cost is $O(X^8)$ including the initial stage. The lengths of stages one and two are respectively $O(X^{13})$ and $O(X^{15})$.

Take a strict half-space walk $T$ of length at most $n$ and a bridge $B$ of length at most $M$ with height at least the span of $T$. Place the connector after $T$, then $B$. The result starts strictly lowest and finishes highest. Repetitions can only be between $T$ and the remainder.
 Count the first stage trivially by its length and each later piece by exposing everything except the preceding stage. Expected coincidences are bounded by
$$
 C\left(X^8+(n+1)\left[X^{13}s_0^{-4}+X^{15}s_1^{-4}+(M+1)s_2^{-4}\right]\right)=O(X^8).
$$
Fix a distance list giving at least half its conditional words with $O(X^8)$ hits. Their weight is still at least $e^{-CX^8}$.

For completeness split the original walk into two strict arms as above. Peel off branches at successive last maxima while their lengths exceed $M$, reflecting the tails. At most $(n+1)/M$ such bridges are stored. Use the first shorter branch as $B$ and its reflected tail as $T$, skipping exhausted arms. Thus the height requirement holds, and reordering as $T$, connector, $B$ is reversible given the lengths and the word. Chronologically erase loops as in #14449 §5. The remaining simple stack is a bridge and there are $O(X^8)$ erased simple cycles including possible two-step returns. Their insertion indices allow exact reconstruction in reverse order. Each cycle splits at a minimum and maximum in a varying coordinate into two weak bridges, reversing one arc. Prepend one step to each and permute axes to store as strict bridges. Record the lengths, axes and cyclic starting indices.

Concatenate all stored bridges. Each integer in the reconstruction data costs $O(\log n)$ bits and there are $O(X^8)$ of them including all cuts. The output length is at most $n+O(X^{15})$. For every input its distinct output-record pairs have total weight at least $z^n\exp(-CX^8)$, since two extra steps per erasure and the initial prepended step have only this cost. Inversion recovers both the input and connector choices. At each possible length all bridges have weight at most one by concatenation. Summing over lengths and records proves the claim.

## Simultaneous displacement

For the whole walk apply the span estimate and (1), using that a diameter $D$ forces some coordinate span at least $D/2$. Take speed parameter $C_\gamma/(4\log n)$ with $C_\gamma$ large enough to give a negative exponent of order $n^\theta$ with $\max(\gamma,1/2)<\theta<1$. The positive $O(\sqrt n)$ cost is absorbed and $c_n z^n\ge1$. This proves the diameter tail and hence the RMS bound by the deterministic bound $n$.

For a specified segment of length $k$, put $u=k/r_n$. The same estimate at threshold $C' k/\log u$ gives critical weight at most $C\exp(C\sqrt k-k/u^{1/4})$ for $C'$ sufficiently large and $u$ large. Cut off the two surrounding pieces and discard cross avoidance. Their weight costs at most $\exp(Cr_n)$ by the new count. The negative exponent dominates $\sqrt k+r_n+\log n$ uniformly for $u\ge f_n\to\infty$ since it equals $r_n u^{3/4}$. Union over at most $(n+1)^2$ choices finishes the proof.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
