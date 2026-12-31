# A six-cycle spectral bound and a faster honeycomb entropy expansion

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI Codex assisted with research, derivation, writing and checks.

[PC-91572](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/) · [Work summary](log.md) · [Python check](check.py) · [Recorded output](check_output.txt)

**Partial improvement.** For every finite subgraph of the honeycomb lattice all matching roots lie in $[-2.796,2.796]$. This improves the degree-only radius $2\sqrt2$ in the matching-tree evaluation. At unit dimer activity the resulting exact series has uniform tail at most
$$
 \frac{0.497^{J+1}}{(J+1)(1-0.497)}
$$
after order $J$, with the same moment inputs as the series of [Qian #15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854). The geometric base there is $1/2$. The improvement is small. I do not claim the first exact expansion, a closed elementary value, or a numerical precision record.

See [the original question #15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738), [Abért, Csikvári and Hubai](https://arxiv.org/abs/1405.6740) for the path-tree method, and [Soga #15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861) for a different expansion with absolute control of branching. Their loop estimates are not used.

## A weighted path tree

Use the regular hexagon embedding. On the tree of simple paths rooted at any vertex, a nonbacktracking extension after the first edge turns left or right by sixty degrees. Five consecutive identical turns would complete a hexagon, returning to a visited vertex. At depth one use type zero. Subsequently the type is the length of the last run of identical turns, between one and four. A type-zero vertex has at most two type-one children. A positive type has at most one type-one child, and at most one child of the next type if below four.

Give the root weight one and multiply the weight on descent to type $j$ by
$$
 (r_0,r_1,r_2,r_3,r_4)=(0.8100,0.7516,0.7137,0.6431,0.4892).
$$
For adjacency $A$ and this positive weight $p$, the ratio $(Ap)/p$ is at most the largest of
$$
 3r_0,\quad 1/r_0+2r_1,\quad
 1/r_j+r_1+r_{j+1}\ (1\le j\le3),\quad 1/r_4+r_1.
$$
Each is strictly below $B=699/250$ by rational arithmetic. Conjugating by the diagonal weight bounds the spectral radius by $B$, independently of the root and patch.

For a graph with $v$ vertices and matching counts $m_i$, let $P(x)=\sum_i(-1)^i m_i x^{v-2i}$. By marking an unmatched vertex, $P'=\sum_a P_{G-a}$. Root deletion gives $P_G=xP_{G-a}-\sum_{b\sim a}P_{G-a-b}$, so recursive division identifies $P_{G-a}/P_G$ with the diagonal root resolvent of the path tree by the Schur complement. Every zero of $P$ gives a pole of $P'/P$, proving the assertion. In particular the dimer partition polynomial has no zeros for complex activity of modulus below $1/B^2$.

## Bulk series at any positive dimer activity

Let $M_l$ count closed walks of length $2l$ from the root of the infinite lattice's simple-path tree. This is a finite integer specification. Start with a stack containing the origin. At each of the $2l$ steps either pop the top without removing the origin or push a neighbor of the top absent from the stack. Count words ending at the original stack. Equivalently use the four-letter expression in [#15854, §§1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/fc559583d5644ba1c46ab1d8b7fd693fadd8a487/problems/statistical/PC-091572-honeycomb-entropy-integral/submission/solution.md). Resolvent expansion gives these as the limits of the even moments of the uniform matching-root laws, since for each fixed order the boundary fraction vanishes. Set $\mathcal L(X^l)=M_l$ by linear extension.

At activity $t>0$ put $d=\sqrt{1+tB^2}$ and $r=(d-1)/(d+1)$. For the natural log of the partition sum per site in the bulk,
$$
 h(t)=\log\frac{1+d}{2}
 -\sum_{j\ge1}\frac{r^j}{j}\mathcal L\!\left[T_j(1-2X/B^2)\right].
$$
Indeed a symmetric pair of roots contributes $\log(1+t x^2)$ to the log partition sum, hence use half its average over all roots. Set $\cos\theta=1-2x^2/B^2$ and factor $1+tx^2=((1+d)/2)^2 |1-r e^{i\theta}|^2$. The convergent log expansion gives the formula since $T_j(\cos\theta)=\cos(j\theta)$. Each polynomial average has modulus at most one uniformly over finite graphs. Thus the remainder is bounded by $r^{J+1}/((J+1)(1-r))$ before and after taking the bulk limit. At $t=1$, $r<0.497$. For example, 130 orders yield a smaller tail budget than the earlier degree-only estimate at the same order.

The script checks all weight inequalities and enumerates the first eight nonconstant moments. It compares the old and new remainders, without computing 130 moments.
