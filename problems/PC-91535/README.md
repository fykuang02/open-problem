# A uniform small-activity region for pair connections at arbitrary rank

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI Codex assisted with research, derivation, writing and checks.

[PC-91535](https://openrsi.foundation/openrsi-physics/commons/p/PC-091535/) · [Work summary](log.md) · [Python check](check.py) · [Recorded output](check_output.txt)

For $0<q<1$ put $v_e=z_e/q$. **For every finite graph**, if $\sum_e v_e\le1/512$, the covariance in the question is nonnegative. It is strictly positive exactly when the two pairs can both be joined in a forest using a common edge on their paths. Using also the finite nullity-five coefficient certificate of [Qian #15564](https://github.com/OpenRSI-Foundation/physics-commons/issues/15564), the bound on the sum can be raised to $1/10$. The first bound is independent of the finite computation. Both apply separately on the common blocks by the usual block factorization. There is no restriction on rank, nullity or degree.

This is partial progress on [#15307](https://github.com/OpenRSI-Foundation/physics-commons/issues/15307) and the question of [Çiçeksiz and Ravichandran](https://arxiv.org/abs/2610.00549). I use the two-color coefficient method and witness criterion from [#15564, proof](https://github.com/QingyunQian/OpenProblemHunter/blob/48e75df17c2499f63a829d6d89e3be473412a735/problems/statistical/PC-091535-random-cluster-block-certificate/submission/solution.md). The extra step is to charge a possible negative coefficient to forests according to the number of **additional** edges. A bound exponential in the entire support would give no uniform threshold for distant terminals.

## Normalization and witnesses

Divide each partition sum by $q^{|V|}$. A configuration $A$ has weight $q^{h(A)}v^A$ where $h(A)=|A|-|V|+k(A)$ and $v^A=\prod_{e\in A}v_e$. Call the normalized determinant $D_0$. A witness $W$ is the union of two simple paths for the specified pairs, with at least one common edge and with acyclic union. If their routes in the block tree have no common block, the connection events are independent. Indeed weights factor across blocks by additivity of nullity and each connection is the intersection of its block connections. If a pair is infeasible its indicator is zero.

Conversely, a common block yields a witness as in #15564. With four distinct entry and exit vertices in a biconnected block, Menger gives two vertex-disjoint paths linking the first pair as a set to the second pair as a set. Extend their union to a tree. The segment between these two paths is common to the desired connections. For three terminals join the two unshared terminals avoiding the shared one, then attach it. Identical pairs and bridges are immediate. Extend the chosen tree by trees on the other blocks. This also works with coincident labels after contractions, excluding constant events.

Each witness monomial has coefficient one in $D_0$. On its tree both paths are required in the first copy of the positive product and none of their common edges could occur just once in the negative product.

## Coefficient estimate

Allow loops, multiple edges and repeated terminals. Let $C(H)$ be the coefficient of the square-free product of all the edges of $H$. Splitting them between the two copies as red and blue gives
$$
 C(H)=\sum_{R\sqcup B=E(H)}q^{h(R)+h(B)} X_R(Y_R-Y_B).
$$
In particular $|C(H)|\le 2^{|E(H)|}$. A forest has nonnegative coefficients, by independence or directly from its unique paths. I claim
$$
 [-C(H)]_+\le 32\sum_{W\subseteq H}8^{|E(H)|-|W|}, \tag{1}
$$
where sums indexed by $W$ run only over witnesses.

First discard isolated nonterminals. A loop multiplies the reduced coefficient by $2q$ and a nonterminal leaf edge by two. At a degree-two nonterminal with two nonloop incidences, either both edges have the same color or the colors differ. In the first case suppress it into a single edge, allowing a loop. In the second case delete both edges and that vertex. The two single-color pendant edges affect neither nullities nor terminal connections. Thus
$$
 C(H)=C(H_{\rm sup})+2 C(H_{\rm del}).
$$
A witness using the replacement edge lifts uniquely using both edges and its number of extra edges is unchanged. One avoiding it is charged at most $8^{-1}+2\cdot8^{-2}$ of its budget. This proves the inductive steps of (1), including the loop and leaf cases by $2/8<1$.

Otherwise remove isolated vertices unless they make a connection impossible. If there are $m$ edges and $p$ remaining vertices then $2m\ge3p-8$ as at most four terminals can have degree below three. With $c\ge1$ components, $h(H)=m-p+c$ gives $m\le3h(H)+8-3c\le3h(H)+5$. If the coefficient is negative a witness exists by the block argument, and every witness leaves at least $h(H)$ extra edges since it is a forest. The crude coloring bound now proves (1).

For a monomial with exponent vector $a\in\{0,1,2\}^E$, delete absent edges and contract all doubled edges $F$. Its coefficient is $q^{2h(F)}C(H)$ for the graph of remaining single edges after contraction, since $h(F\cup R)=h(F)+h_{/F}(R)$. Fix a spanning forest of $F$. Each witness downstairs lifts by joining its edges and terminals in those trees and pruning to the desired paths. The common single edge is retained. Distinct witnesses lift distinctly by projection. Thus (1) applies with $|a|$ in place of $|E(H)|$ and $W$ a subset of the original support. For a negative coefficient the extra degree $r=|a|-|W|$ is at least one, or at least six using the finite certificate, since $r\ge h(H)$. The latter input is Qian's coefficient result for nullity at most five, including contraction and parallel reduction. I have not rerun its enumeration.

## Summing the possible losses

Write $s=\sum v_e$ and let $r_0=1$ or $6$ respectively. For any given witness the spare exponents are at most two per edge. The sum of their monomials of degree $r$ is at most $s^r$, and also at most $(2s)^r/r!$ by the multinomial theorem. Consequently
$$
 D_0\ge\sum_W v^W\left(1-32\sum_{r\ge r_0}8^r
 \min\{s^r,(2s)^r/r!\}\right).
$$
At $s=1/512$ the first geometric loss is at most $32/63$. At $s=1/10$ with $r_0=6$ the second loss is at most $32(8/5)^6/[720(1-8/35)]<1$. This proves the two assertions. No sign for every individual coefficient at high nullity or general activity is claimed.

The check tests the suppression identity on colorings, the double-edge contraction normalization and both tail budgets.
