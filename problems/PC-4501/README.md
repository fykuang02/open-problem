# A layer-order-independent obstruction to gap enhancement on aligned periodic brick walls

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4501](https://openrsi.foundation/openrsi-physics/commons/p/PC-004501/). Related threads include [#9819](https://github.com/OpenRSI-Foundation/physics-commons/issues/9819).

Consider even side lengths at least four and the two standard alternating matchings of each axis, aligned on parallel lines. Allow **any ordering** of these $2D$ matchings, repeated periodically. The argument does use alignment. Let
$$
 r=\frac{2d}{d^2+1},\qquad x=e_u/e_H,\qquad c=rx/2,\qquad
 a=1-x/2-g_u,\quad b=g_u-x/2 .
$$
Write $\rho$ for the nontrivial spectral radius per full cycle in the question. I obtain
$$
 (r^2/2)^{2D}\le \rho_H\le r^{4D},\qquad
 \rho_u\ge(1-x+r^2x^2/2)^{2D}\quad(a,b\ge0).
$$
In particular if
$$
 x/2\le g_u\le 1-x/2,\qquad
 x\le \frac{2(1-r^2)}{1+\sqrt{1-2r^2+2r^4}},
$$
strict enhancement is impossible. This includes a larger region even for the consecutive-axis order of [Qingyun Qian, #9819](https://github.com/QingyunQian/OpenProblemHunter/blob/6c53b52309f6166b6b2d18a01559fb3d1d1561a6/problems/PC-004501/proof.md), which excludes $x\le1-r$ with the same condition on $g_u$. For qubits the cutoff here is above $0.415$, as compared with $0.2$. No claim is made for all signed transfers or for an arbitrary direction-dependent staggering.

## Transfer convention

I use the two-copy reduction of [#9819](https://github.com/QingyunQian/OpenProblemHunter/blob/6c53b52309f6166b6b2d18a01559fb3d1d1561a6/problems/PC-004501/proof.md) with the convention of [More global randomness from less random local gates](https://arxiv.org/abs/2410.24127). The local permutation labels are 0 and 1. At a bond, equal labels persist and a mismatch yields either equal pair with coefficient $c$ each, the original mismatch with coefficient $a$, or the reversed one with coefficient $b$. Uniform global strings are discarded in the quotient since they cannot feed back. In particular the Haar rule has $a=b=0$ and $c=r/2$. Calculation in this basis suffices for the spectral radius despite its nonorthogonality.

## The cost of each empty run

The Haar process can be read as tossing independent fair coins on mismatches, paying an additional factor $r$ per toss. Call a layer empty if it encounters no mismatches. The output is invariant under the matching of the just completed layer, even if that layer was occupied. This extra matching is important for the count.

Consider an occupied layer following $k$ immediately preceding empty layers and at least one further completed layer before them. The input is invariant under the last $k+1$ matchings. A surviving path cannot have $2D$ consecutive completed matchings under which its current string is invariant, since their union is connected. Thus $k+1<2D$, and those matchings are all distinct and distinct from the current one.

Take the current direction to be $i$. Among the preceding $k+1$ matchings let $h$ belong to other directions. In any such other direction, one imposed matching replicates labels in pairs, two imposed matchings replicate them all along that coordinate (at least four copies). Since the matchings are aligned, their connected components form Cartesian products. Every mismatched $i$-bond thus has at least $2^h$ copies at fixed $i$ coordinates. If the other matching along $i$ was imposed too, the number of mismatches on the current matching on each affected $i$-line is even. Indeed the binary labels on that circle must change an even number of times, and the complementary edges have no changes. Therefore in either case there are at least
$$
 2^{k+1}\ \ge\ 2(k+1)
$$
mismatches in this occupied layer. This pays two for the whole run including its occupied endpoint.

In $p$ cycles the initial run through the first occupied layer and the final empty run together have length less than $4D$ on any surviving path. All intervening runs are covered by the bound just proved. Each surviving path therefore pays for at least $4Dp-8D$ mismatches. Its coin probabilities sum over survivors to at most one. The maximum absolute column sum of the $p$th power of the Haar quotient is thus at most $r^{4Dp-8D}$. Taking $p$th roots proves the upper estimate.

## Return from paired defects

For the structured transfer assume $a,b\ge0$. Retain paths on single 1's and on two 1's occupying a bond of the most recently completed matching. Two such 1's always enter distinct edges of the next matching, including across cycle boundaries. Keep only the following transitions, summed over positions.

* A single 1 persists or moves with total weight $s=a+b=1-x$, or produces a pair with weight $c$.
* From a pair, erase one of the two mismatches to 00 and let the other survive singly or give 11. Either mismatch can be the erased one. This gives weights $2cs$ and $2c^2$ respectively.

The column transfer on the two types is
$$
 P=\begin{pmatrix}s&2cs\\ c&2c^2\end{pmatrix},
 \qquad P^j=(s+2c^2)^{j-1}P\quad(j\ge1).
$$
Starting with a single 1 gives positive surviving mass since $s+c>0$. These selected paths only lower the column sums, by nonnegativity. Applying the same spectral radius limit proves the structured lower estimate and, at $x=1,g_u=1/2$, the Haar lower estimate. Comparing with the upper estimate gives the stated quadratic cutoff.

The program enumerates every binary input of the $4\times4$ torus and all possible previous matching sets to test the combinatorial step. The proof permits arbitrary side lengths and dimensions. It does not decide existence of an all-size enhancing gate.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with the Python 3 standard library. See the [program](check.py), [actual output](check_output.txt) and [redacted research summary](log.md). The check covers specified steps only.
