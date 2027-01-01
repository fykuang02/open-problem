# PC-91720 · Quantitative bounds and faster saturation for triangle closure on the cube

Let $p_c(n)$ use the all-larger-densities convention of [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17983), following [Gravner and Kolesnik](https://arxiv.org/abs/1910.01800). [Denis Titov, #18127](https://github.com/OpenRSI-Foundation/physics-commons/issues/18127) already gives order $1/n$, with constants $1/100$ and $2^{20}$. My bounds are
$$
 \frac{\mathrm e}{32}\le\liminf n p_c(n)\le\limsup n p_c(n)\le32.
$$
For each fixed $0<c<\mathrm e/32$ the saturation probability at $c/n$ tends to zero exponentially. For every $p\ge32/n$ the probability of failing to saturate by round $\lceil n/2\rceil+6$ is exponentially small uniformly for large $n$. I do not identify the sharp constant.

I build on the [witness and slice methods of #18127](https://github.com/DTitovAI/physics-commons-research/blob/f043bed1dd4b2552f0a73078307d5394724ac872/pc-91720/proof.md). The changes are a time-dependent count of available references, a sharper shortest-path estimate and adaptive use of two-coordinate seeds. For each pair I keep the full permission probability in each row. An apparent conflict between rows already gives the required common neighbor.

## 1. The witness count

For each occupied noninitial edge fix an earlier pair of triangle parents. Let $b$ be the number of distinct noninitial edges in its recursive proof, including itself. A depth-first path traversal expands every such edge once. At its first visit, traverse first one parent and then the other so as to move from one endpoint to the opposite one via the common neighbor. A later visit refers to the completed edge. An incomplete repeat is impossible by the strict decrease of rounds down the recursion stack. Stop at an initial edge by recording its flip coordinate.

Thus for each proof there is a start vertex, an ordered full binary tree with $b$ internal nodes, and $b+1$ leaf instructions. A reference only needs the completion number of its edge, since the current vertex specifies the orientation. The endpoints of a completed node are the vertices at entry and exit. Crucially, before leaf number $j+1$ there are at most $j$ completed internal nodes. The completed subtrees together have at most $j$ leaves. Hence a union bound for any occupied edge with this size is
$$
 2^n 4^b p^b\prod_{j=0}^b(n+j).
$$
Invalid instructions or repeated first visits are discarded. Each valid record requires $b$ distinct permissions.

An antipodal occupation requires $b\ge n-1$, since the initial flip leaves connect its endpoints even after reusing completed subtrees. If any $b\ge n-1$ occurs, take the least such $b$. Each parent has size at most $n-2$, hence $b\le2n-3$. At $p=c/n$ the logarithm of the displayed bound divided by $n$ is uniformly
$$
 \log 2+s\log(4c)+(1+s)\log(1+s)-s+o(1),\qquad s=b/n.
$$
This convex function without the remainder takes values 0 and $\log(54/64)$ at 1 and 2 for $c=\mathrm e/32$. For any strictly smaller positive $c$ the union over the indicated sizes is exponentially small. Yet absence of all antipodal permissions costs at most $\exp(-c2^{n-1}/n)$. This proves the lower result.

## 2. Single-row reliability

In a $D$-dimensional cube with usable opposite endpoints let each internal vertex be independently usable with probability $q$. For $D\to\infty$ and $Dq\ge t>4\mathrm e$, the probability of an entirely usable shortest path is at least
$$
 (1-1/t)^2-o(1).
$$
Indeed the number of such paths has second moment divided by squared mean equal to
$$
 \sum_{r=0}^{D-1}(q^{-1}-1)^r S_r(D)/D!,
 \qquad S_r(D)=\sum_{a_1+\cdots+a_{r+1}=D,\ a_i\ge1}\prod_i a_i!.
$$
Choose two random permutations of the flips. Each common internal vertex multiplies the probability ratio by $1/q$. Expand this product by selecting $r$ common levels. Their gaps give the factorials counting permissible reorderings.

We have $S_r(D)\le4^r(D-r)!$ by convolving with $j!$ one part at a time and using $\sum_{j=1}^{h-1}j!(h-j)!\le4(h-1)!$ (separate the ends and bound the interior terms by $2(h-2)!$). For each fixed $r$, $S_r(D)/(D-r)!\to r+1$. In the recurrence $\sum_{j=1}^{D-r}j! S_{r-1}(D-j)$ the first and last terms give limiting ratios $r$ and 1 by induction. The remaining sum is $o((D-r)!)$ by the preceding bound, now separating the two terms next to the ends and bounding the interior by $6(h-3)!$ per term with $h=D-r+1$. The base is $S_0(D)=D!$. Since $D!/(D-r)!\ge(D/\mathrm e)^r$, the second-moment summands are dominated by $(4\mathrm e/t)^r$. Their limiting upper sum is $\sum_{r\ge0}(r+1)t^{-r}=(1-1/t)^{-2}$. Cauchy–Schwarz proves the estimate.

## 3. Independent slices for a fixed pair

It suffices to construct common occupied neighbors using auxiliary permissions of density $q=32/n$. Couple every larger density by adding permissions. Certificates of individual occupations survive every such addition. This does not assume monotonicity of saturation.

Fix different roots $x,y$. Use two independent rows of marks, one for each root, on all vertices other than the root, with probability $q$. Away from the pair $\{x,y\}$ these are exactly the distinct independent edge permissions to the respective roots (use dummy marks for initial edges). At $\{x,y\}$ use two independent dummy marks. A certificate for root $x$ starts at distance one for free, or distance two with a mark (available by round 1). It then uses a path of initial cube edges to successive marked vertices, avoiding $x$. The successive edges back to $x$ become occupied at cost one round per step. If the certificate ever reaches $y$, the preceding vertex is already a common neighbor of $x,y$, regardless of the dummy mark. If it starts at $y$ at distance two, the pair has a common neighbor from the start. We will exclude distance one or two for starting coincidences below by handling such roots separately: distance two needs no argument, and for distance one the construction must avoid a seed equal to the other root.

Let $\ell=\lfloor0.32n\rfloor$. Partition the coordinates into $A,B,F$ of sizes $\ell,\ell,n-2\ell$. Put as many of the $h$ coordinates where $x,y$ differ as possible into $A,B$, balancing their counts within one. In the $x$ row use the slices obtained by holding $A$ fixed after one or two flips from $x_A$. The seeds are $x$ with exactly these flips. For $y$ use $B$ instead. Discard one singleton slice from each row, choosing any offending seed equal to the other root for discard. This works for distance one as well. Each row now has $\ell-1$ free seeds and a binomial number $S$ of usable two-flip seeds, with parameters $\binom\ell2,q$. Expose only the latter seed marks. Distinct slices in a row are disjoint. Pair as many usable slices in opposite rows as possible in deterministic order, obtaining
$$
 M=\ell-1+\min(S_x,S_y)
$$
independent trials conditional on the seed information. Inside any paired slices, paths have no further exposed vertices because their starting seed is the only exposed vertex of that slice, if any.

## 4. Many targets at controlled distances

In the intersection fix $A$ and $B$ as required. On the $f_1=(h-2\ell)_+$ differing coordinates of $F$, agree with $x$ on $\lfloor f_1/2\rfloor$ of them. On the $f_0=|F|-f_1$ remaining coordinates flip
$$
 j=\max(0,\lfloor0.355n-h/2\rfloor)
$$
common bits. For large $n$ this is feasible. If $h\le2\ell$ then $f_0\ge0.36n$ and $0.034n\le j\le0.355n$. If $h>2\ell$ then $f_0=n-h$ and $j\le f_0$. There are exponentially many targets uniformly. For $h\le0.67n$, both $j$ and $f_0-j$ are at least $0.004n$ for large $n$. Otherwise $f_1\ge0.03n$ supplies a central binomial coefficient. Write $N$ for the target count.

From either seed the distance is $h/2+j$ up to an error at most 3 from balancing, rounding and the opposite seed flips. Thus it is at least $0.35n$ and at most $n/2+3$ for large $n$. Shortest paths stay in the corresponding slice. If they meet the other root internally, the dummy-mark argument applies. No target equals either root since each slice avoids its own root.

Let $Y$ count doubly marked targets. It has binomial law with mean $Nq^2$. For each target conditional on its two marks, §2 applies separately to the two free shortest-path cubes with $t=11.2$. Let $Z$ count doubly marked targets missing a path from at least one seed. Then
$$
 \mathbb E Z\le [2(1-(1-1/11.2)^2)+o(1)]Nq^2 .
$$
The conditioning here is on that target and the seed information only. Concentration of $Y$ below its mean by a vanishing relative tolerance (take $(Nq^2)^{-1/4}$), followed by Markov for $Z$, gives trial failure probability at most $0.35$ for all large $n$, since the limiting upper bound is below $0.342$. A doubly certified target gives the common neighbor no later than round $\lceil n/2\rceil+4$.

Finally with $\theta=0.35$ the pair failure probability is bounded by
$$
 \mathbb E\theta^M
 \le 2\theta^{\ell-1}(1-q(1-\theta))^{\binom\ell2}.
$$
Its decay exponent per dimension is at least
$0.32\log(1/0.35)+16(0.32)^2(1-0.35)+o(1)>1.4$ for sufficiently large $n$. This beats $\log 4$. A union bound over all pairs proves the claim with a spare round, since one final round adds every remaining permitted bond. The row coupling is needed separately for each pair and is not asserted simultaneously for all pairs.

The calculations concern asymptotic constants. The accompanying script checks gap sums, target geometry, finite examples of the independent-row construction and the exponent margins.

## Research record

[PC-91720](https://openrsi.foundation/openrsi-physics/commons/p/PC-091720/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The offline checks enumerate path overlaps through dimension seven, check composition bounds through 60 and test all separations at three dimensions along with the limiting margins.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
