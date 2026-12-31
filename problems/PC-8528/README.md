# A short-return transfer bound for vacant-boundary honeycomb loops

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8528](https://openrsi.foundation/openrsi-physics/commons/p/PC-008528/). Related threads include [#5484](https://github.com/OpenRSI-Foundation/physics-commons/issues/5484).

## Statement

On every cycle-filled finite subgraph, in particular every simple-cycle domain in the question, the probability that a loop of length at least $k$ surrounds a fixed vertex is at most $C n e^{-ck}$ when $0<x\le x_0$ and $n\ge n_0$ for **any** row below. The positive constants are uniform within each row.

| $x_0$ | $n_0$ here | #5484 Table 1 | $\theta$ here |
|---|---|---|---|
| $13/20$ | 50 | 52 | 1/4 |
| $1/\sqrt 2$ | 80 | 85 | 1/3 |
| $4/5$ | 143 | 155 | 1/2 |
| $1$ | 350 | 401 | 4/5 |
| $3/2$ | 1510 | 1870 | 1 |
| $5/3$ | 2250 | 2711 | 1 |
| $2$ | 4300 | 5092 | 1 |
| $3$ | 20500 | 22254 | 1 |
| $5$ | 170000 | 177850 | 1 |

For comparison see [Glazman–Manolescu](https://arxiv.org/abs/1810.11302) and [Duminil-Copin et al.](https://arxiv.org/abs/1412.8326). The proof uses the shift estimate of [#5484, Lemmas 2.1–2.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/722261287dcd28e37bf4a806c5dc9e1f8f9d2035/pc-8528/proof.md). The new count couples the two parity classes of that proof through forbidden short returns. It uses a finite representation even for arbitrarily long runs. It does not settle small $n$ or arbitrary $x$.

## Input and upper weights

Start at a directed edge of a counterclockwise simple polygon with $\ell>16$ edges. Its turns are left or right through $60$ degrees. Form the cyclic word of length $\ell$ with $b_i=1$ for two successive **different** turns and zero for equal turns. Separate even and odd positions. Each parity has a zero. On each parity read cyclically in groups $1^{m-1}0$ (including $m=1$). The quoted shift and induced-path lemmas bound the probability of the given polygon by
$$
 n\prod_m a_m,\qquad
 a_m=x^m Z_m^{-1/6},\quad Z_0=1,\quad Z_1=1+nx^6,\quad
 Z_m=(1+x^4)Z_{m-1}+(nx^6-x^4)Z_{m-2}.
$$
Here the product includes one factor per group in both parities. In brief, the six shift directions each give a denominator formed from partition functions of induced paths of hexagons. Taking their geometric mean gives the sixth root, and the run identity identifies the lengths. We use these lemmas as inputs. The induced-path sum counts subsets $A$ of $[m]$ with weight $n^{t(A)}x^{4|A|+2t(A)}$ for $t(A)$ occupied intervals. Thus $Z_m/x^{6m}$ decreases in $x$ and increases in $n$. Fix the weights at the worst endpoint (use the slightly larger $707107/10^6$ for the irrational endpoint).

Replace $Z_m$ above length $K=16$ by $\widetilde Z_m=nx^6\widetilde Z_{m-2}$, keeping exact values through $K$. This is a lower bound by taking position $m$ occupied and $m-1$ vacant. Write $\widetilde a_m=x^m\widetilde Z_m^{-1/6}$, including $\widetilde a_0=1$. The successive ratios $w_j=\widetilde a_{j+1}/\widetilde a_j$ have period two from $j=K$. Define $\alpha$ as the product of $\widetilde a_m$ for the polygon.

## A finite matrix for the weighted count

Forbid every binary word of length at most 14 coding a return to the starting vertex. A word of length $l$ gives $l+1$ turns, hence $l+2$ edges. Start east with first turn left. Each next bit either changes or preserves the turn. Rotation and reflection do not affect closure. Returns require even length by bipartiteness. The script builds the minimal list by discarding words already containing a forbidden factor. No polygon under consideration contains any listed word.

The state consists of a pair of indices $a,b$ for the upcoming and following parities, and the longest suffix of the past that is a proper prefix of a forbidden word, allowing the empty prefix. Start at $(1,1,\varnothing)$. Retain both bit choices except forbidden completions, updating the suffix by longest matching suffix. Give bit 0 weight $w_0$ and successor indices $(b,1)$. Give bit 1 weight $w_a$ and successor indices $(b,a+1)$ with $K+2$ replaced by $K$. Thus each parity charges $\widetilde a_1$ at a zero then applies consecutive ratios for the following ones. This cyclic convention telescopes to $\alpha$ because each zero with its following ones counts the same multiset of lengths as each zero with its preceding ones.

Only the initial indices may disagree with the cyclic convention. The loss is bounded **independently of length**. Before the first zero on either parity, a string of $r$ ones started with index $i$ contributes $\prod_{k=0}^{r-1}w_{i+k}$. Its ratio to the same product started with index 1 lies between fixed positive constants by eventual period two (complete tail pairs cost the same). From the first zero on, the indices agree. Starting the suffix machine empty only relaxes constraints.

Use $\widehat\mu=184776/100000>\sqrt{2+\sqrt2}$, an upper bound for the honeycomb connective constant by [Duminil-Copin and Smirnov](https://arxiv.org/abs/1007.0575). Give each transition of weight $w$ the matrix entry
$$
                   (\widehat\mu^{1-\theta}w)^{1/\theta},
$$
summing parallel entries. For each row the script verifies an entrywise positive vector $v$ with $Mv<v$. Specifically it rounds each individual transformed weight **up** to a multiple of $1/D$, $D=10^9$, by integer powers with rational inputs. Iteration with upward rounding merely searches for the vector. Acceptance tests the strict inequality by integers with the upper weights. Consequently $M^\ell\mathbf1\le C\gamma^\ell\mathbf1$ with $\gamma<1$.

At a fixed initial edge and initial turn every binary record determines at most one polygon. Thus
$\sum(\widehat\mu^{(1-\theta)\ell}\alpha)^{1/\theta}\le C\gamma^\ell$.
There are at most $C\widehat\mu^\ell$ such polygons by dropping the closing edge. Hölder gives $\sum\alpha\le C\gamma^{\theta\ell}$, also directly for $\theta=1$. The count of possible starting edges for a surrounding polygon is $O((1+\ell)^2)$ since the enclosed region lies in its convex hull. Summing the resulting convergent exponential bound and absorbing the finitely many smaller lengths proves the claim.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 with the standard library. See the [script](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The finite checks cover only the indicated steps.
