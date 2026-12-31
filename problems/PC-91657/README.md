# A quasipolynomial lower bound on the excess entropy of finite-memory walks

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91657](https://openrsi.foundation/openrsi-physics/commons/p/PC-091657/). Related threads include [#16483](https://github.com/OpenRSI-Foundation/physics-commons/issues/16483) · [#14453](https://github.com/OpenRSI-Foundation/physics-commons/issues/14453) · [#3658](https://github.com/OpenRSI-Foundation/physics-commons/issues/3658).

Let $c_m,\mu,\lambda_k$ have the square-lattice conventions of the question and put $z=1/\mu$. Define
$$
 h=4(k+2)^2,\quad Q=\max_{0\le m\le 10h} c_m z^m.
$$
For all sufficiently large integers $k$ I obtain, with absolute constants,
$$
 \log(\lambda_k/\mu)\ \ge\ c k^{-C} Q^{-13}. \tag{1}
$$
In particular, taking [Huai-Ming Yu's PC-15458 counting bound, Eq. (2)](https://github.com/hmyuuu/OP/blob/c07bc5152724859e708d8b17a425a078315bdfe7/problems/pc-015458-enumerative-critical-exponent-43-32-square-lattice-saw/proof.md) as input,
$$
 \log(\lambda_k/\mu)\ge \exp\{-C'(\log k)^{5/2}(1+\log\log k)^2\}.
$$
There is also a consequence independent of that input. **If** the question's power-saving upper bound holds, then the excess entropy is sandwiched between two inverse powers. Indeed [Lu, Prop. 10.1](https://arxiv.org/pdf/2612.12470v2#page=34) then bounds $Q$ polynomially. The lower bound leaves the question open.

The construction is a surgery on a long ordinary walk. In each of many slots there is the option of replacing an interval by a closed circuit that obstructs full self-avoidance but respects memory. Merely marking the replacement sites would lose the entropy gain. Instead the first repetition locates a replacement to polynomial precision, even if after such a surgery the walk crosses its distant past many times.

## 1. Turns with critical mass

Weight each step by $z\in[1/3,1/2]$ and root each step sequence at zero. For some common length $\ell\in[k+1,h]$ and displacement $(u,v)$ with $u\ge k+1$, there is a family of ordinary self-avoiding walks of mass at least $c k^{-C} Q^{-3}$ with
$$
 X_t\ge0,\qquad Y_t\le v\qquad(0\le t\le\ell).
$$
This uses the supporting-plane turn idea of [Yu and Qian, PC-90132, §§3–4](https://github.com/hmyuuu/OP/blob/3e476a37c0404fee4615c364b3d91e87cddcf8be/problems/PC-090132-3d-saw-hitting-probability/proof.md) in two dimensions with a simpler prescribed-length argument.

Start from all $h$-step self-avoiding walks, of total mass at least one by submultiplicativity. Since $h+1>(2k+2)^2$, some coordinate has span at least $2k+2$. Use lattice symmetries to put this coordinate on the horizontal axis, and choose a visit to its minimum preceding a visit to its maximum. Between them split at a maximum of $Y$. Retain a piece with at least half the horizontal advance. If the second piece was chosen, reverse it and reflect horizontally. From its own root the retained piece has the asserted supports. The cuts, symmetries, choice of piece and displacement take at most polynomially many values. The three discarded pieces at fixed lengths cost mass at most $Q^3$ when considered separately. Their step sequences and the recorded choices together with the retained piece recover the input, proving the assertion by summation.

## 2. A connector with a forced repetition

Choose four turns independently from this family. Use them in succession rotated by $0,90,180,270$ degrees counterclockwise. Insert one east step before the first, one north before the second, one west before the third and one south before the fourth. Append one east step. This gives length $s=4\ell+5$ and total mass $M\ge c k^{-C}Q^{-12}$ by unique cuts. The four turn displacements sum to zero, and so do the first four inserted steps. The walk is back at its start **before** the final east step.

This connector can be used between any prefix ending at a weak horizontal maximum over its last $k$ steps and any suffix beginning at a weak horizontal minimum over its first $k$ steps, using translated step words. All pieces individually are self-avoiding. Two adjacent pieces are on opposite sides of a separating step by the two support inequalities. Any two nonadjacent pieces have an intervening turn longer than $k$. Thus all new repeats have gaps greater than $k$.

## 3. Finding two cuts in each slot

Partition a self-avoiding walk of length $N=2h m$ into $m$ slots of $2h$ steps. In the first $h$ steps of each slot there is a time $i$ at least $k$ steps from the left edge where the horizontal coordinate is a weak maximum or minimum over its preceding $k$ steps. Indeed, absent such a time, each new value from index $k$ onward is strictly between the preceding window extremes. Each block of $k$ new values then has integer range at least two smaller than the previous block's, starting with range at most $k-1$. This is impossible before using all $h$ steps. In the second half the reversed argument finds a time $j$ with $k$ steps still available where the horizontal coordinate is a weak maximum or minimum over its next $k$ steps. Choose deterministically, with $i$ strictly before the midpoint and $j$ strictly after it, possible by the same bounds.

Select an arbitrary subset of slots. Replace the interval $[i,j]$ of each selected slot by one connector, reflecting that connector horizontally if the past support has the opposite sign. Reflect the entire subsequent word horizontally as needed to give the correct future support, always in the current frame, and translate it to join. All selected cuts remain valid in their transformed frames. Consecutive replacements have at least $2k$ unchanged steps between them, so the result is memory-$k$ legal by §2.

## 4. Decoding and growth

For any output and fixed $N$, parse from the start. The unchanged word before the next connector is self-avoiding. A repetition measured **only from the current parsing origin** must occur by the end of that connector, since it contains its own return. If none occurs there is no next connector. Thus the first repetition gives at most $s+1$ possible start times for this connector. Given a choice, skip $s$ steps and begin again with an empty history at its endpoint. This handles earlier-than-planned repeats against the preceding unchanged interval.

For outputs with $a$ replacements the total number of parses is at most $(s+1)^a$. For each connector record the length $j-i\le 2h$ of the deleted word and the orientation choices, at polynomial cost per connector. The original slot indices now follow from adding back the deleted lengths and subtracting the connector lengths in order. The orientations and the connector words determine all four turn choices per site. The discarded words have total weight at most $Q^a$ at the recorded lengths. These data recover the full input and selected subset.

More explicitly let $P=P(k)\ge1$ be a polynomial dominating the product of the parse and record costs **per replacement**. Weight the input by $z^N$, the chosen connectors by $z^{as}$, and discount by $(PQ)^{-a}$. For each output and fixed $a$ the resulting summed weight is at most $z^{\text{output length}}$, because the excess exponent before discount is exactly the number of deleted steps. Sum over $a=0,\ldots,m$ to obtain
$$
 (1+M/(PQ))^m \le c_Nz^N(1+M/(PQ))^m
 \le (m+1)\sum_{j=0}^{(2h+s)m} w_k(j)z^j .
$$
The two uses of $j$ here and in the cut definition are independent indices. Taking logarithms, dividing by $m$ and letting $m$ tend to infinity at fixed memory gives
$$
 (2h+s)\log(\lambda_k/\mu)\ge\log(1+M/(PQ)),
$$
since $\lambda_k\ge\mu$. Inserting the lower bound on $M$ and using $h,s=O(k^2)$ proves (1).

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
