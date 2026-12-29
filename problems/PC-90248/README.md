# A finite-intensity scaling function for the cost of backward steps

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90248](https://openrsi.foundation/openrsi-physics/commons/p/PC-090248/) · Research extension · Pending independent review

## Two limits

Use the marked-edge model of [#2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454). An east or north step scores its edge mark. A west or south step costs one. Let $G=U_m-M_m$ be the gain from allowing west and south steps in an $m$ by $m$ square. The A contribution [#2550](https://github.com/OpenRSI-Foundation/physics-commons/issues/2550) resolves [Zhang's question](https://arxiv.org/abs/2612.20385) in the volume-first limit. The [original list argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lists.md) also counts the fourth-order term at fixed $m$. Here the mean number of marks stays of order one.

For $q=\rho/m^2$ I obtain locally uniformly on $\rho\ge0$
$$
 m^3\mathbb E_q G\ \longrightarrow\ F(\rho),
 \qquad F(\rho)=\rho^4/3-4\rho^5/15+O(\rho^6).
$$
$F$ extends to an entire function with computable coefficients, and $F(\rho)\ge e^{-2\rho}\rho^4/3$. This result does not give the leading constant when $m\to\infty$ at fixed $q$.

## Counting the constrained coordinates

Let $N=2m(m+1)$ and $H_k(m)$ be the sum of $G$ over all unordered sets of $k$ marks, interpreted as zero when $k>N$. As in [#2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454), for an ordered sublist of distinct marks use score equal to its length minus the total coordinate deficits from each head to the next tail. Connecting with minimum deficits proves attainability of at least that score. Loop deletion and recording the forward marks of a simple optimum prove the reverse inequality. $M_m$ uses lists with zero deficit.

Take an optimal list of minimum length $l$ when $G>0$. At a positive-cost gap $j$, deleting the prefix or suffix shows the gap cost is strictly below $\min(j,l-j)$, so $2\le j\le l-2$. Let $x$ be one coordinate with negative gap, where each gap is next tail minus current head. Both adjacent gaps in this coordinate are nonpositive and marks $j,j+1$ make zero $x$ advances. Indeed deleting mark $j$ saves at least one unit if its incoming gap is positive or its advance positive, since its outgoing gap is negative. Other coordinates cannot cost more after deletion. A tie violates minimality. The other deletion is symmetric. Thus four tails $j-1,\ldots,j+2$ have $x$ range at most $k+2$ since total deficit is at most $l$. This is a finite-list variant of the quadruple mechanism in §1 of [#2550](https://github.com/OpenRSI-Foundation/physics-commons/issues/2550).

For a uniformly chosen $k$-set, any four specified draws without replacement have probability $O(m^{-3}(k+2)^3)$ to lie that close in one coordinate. Condition on the first, then use at most $2(m+1)(2k+5)$ eligible edges at each draw and denominator at least $N-3$. Consequently
$$
 m^3 H_k(m)\le C(k+2)^8 {N\choose k} . \tag{1}
$$

For fixed $k$, $H_k(m)$ is eventually polynomial of degree at most $2k-3$ for $k\ge4$. To see this, label the marks, choose their directions and the two weak orders of their tail coordinates. For each coordinate sort the distinct values and include the gaps to $0,m$ as well as internal gaps. Classify each gap by its exact value through $k+2$, or as large. Boundary gaps can be zero. These data determine edge validity, distinctness and both scores. A large difference in the wrong direction already costs more than the available marks. For $r$ large gaps and sum $s$ of specified gaps, the count in that coordinate is
$$
 {m-s-(k+3)r+r-1\choose r-1}
$$
eventually when $r>0$, and vanishes eventually when $r=0$. Each tied pair of consecutive labels or short internal gap loses one degree from the maximum $k$, as does any short boundary gap. The four close tails cost at least three degrees. Sum over classes and divide by $k!$.

Putting $a_k=\lim_m H_k(m)/m^{2k-3}$ gives
$$
 F(\rho)=e^{-2\rho}\sum_{k\ge4} a_k\rho^k .
$$
Indeed multiply each term of the exact Bernoulli sum by $m^3$. On $|\rho|\le R$, (1) bounds its absolute value by $C e^{4R}(k+2)^8(4R)^k/k!$, proving local uniform convergence and justifying coefficient extraction.

## Fifth-order interaction

By the count of [#2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454), $H_4=2m[\binom{m+2}4+2\binom{m+1}4+\binom m4]$, so $a_4=1/3$. For $k=5$, only classes with exactly three lost degrees matter. Call the constrained direction horizontal. The four close marks form one group, the other lies strictly to one side, and all heights are widely separated. Any scoring list of interest respects height order. A positive-cost gap forces the same four close marks in the list, since no other four are close. There is only one possible such gap, between the middle two of the group. Its deficit is one by deleting the shorter side of the list, which contains two marks even if the fifth mark is used.

In fact the quartet has the exact pattern of [#2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454). The two adjacent horizontal gaps are zero. If one were negative it would itself force a different quadruple. The first pair thus ends on column $i+1$, the second starts on $i$, and both middle edges are vertical. The group alone scores three against a monotone two. A distant extra mark to the left can be included along with all four only if its height lies below all four. For that case both maxima increase by one. For any other height the unrestricted optimum is at least three and no list with positive deficit can improve on three. A monotone three exists precisely when the extra left mark precedes the third group mark in height, as it can then precede the final pair. Hence three of the five possible insertion slots preserve the gain, namely below all or above the third mark. Reversing the order and rotating by a half-turn gives the reflected count for a right mark.

The five height ranks are equinumerous to leading order by the gap count. The left/right split and orientations do not affect these proportions. Adding one of $2m^2+O(m)$ edges to each leading quartet therefore gives $a_5=2a_4(3/5)=2/5$. Configurations with another short gap, boundary contact or tie contribute $O(m^6)$, and the group is unique at leading order. Multiplication by $e^{-2\rho}$ gives the stated coefficient. The check below uses direct path scores on representatives of all five-slot cases.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [dated record](log.md). The finite tests do not establish the asymptotic claims. OpenAI Codex assisted with literature comparison, the mathematical argument, programming, checks and drafting. No independent human review of this note is claimed.
