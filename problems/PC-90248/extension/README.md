# The backward-step gain across all finite square sizes

Feng-Yuan Kuang (Huazhong University of Science and Technology) · PC-90248 · Proposed extension, pending review

In the [square formulation #2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454) of [Zhang's question](https://arxiv.org/abs/2612.20385), let $h=\sqrt q$, $x=mh$, $G=U_m-M_m$. The edges of a square of side $m$ have independent Bernoulli marks. Marked east or north steps pay one, unmarked ones zero, and each west or south step costs one. Endpoints are opposite corners in increasing order. I obtain for absolute positive constants, simultaneously for every integer $m\ge2$ and sufficiently small $q>0$,
$$
 c m q^2\min(1,x^4)\le\mathbb E G\le C m q^2\min(1,x^4). \tag{A}
$$
For $m=1$ the gap is zero. In particular the [finite-intensity function](https://github.com/fykuang02/open-problem/blob/e5fbc9bf9408e2b825cb47ce15e720aa00404038/problems/PC-90248/README.md) satisfies $F(\rho)\asymp\min(\rho^4,\rho^2)$ by inserting $q=\rho/m^2$ and taking the limit from that note. The large-intensity leading coefficient remains unknown.

I use estimates of Xinglang Zhang and Zhiqing Cui in [#2550](https://github.com/OpenRSI-Foundation/physics-commons/issues/2550), hereafter [ZC](https://github.com/DelicateNorman/pc-90248/blob/630ef375edf599457ada35be3268480e2f502feb/submission/proof.md). They proved the volume-first upper bound. The lower bound uses their [count](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lists.md) and [switching estimate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lower.md). The contribution here is upper control at every intermediate size. An additive constant, a bare exceptional probability independent of $h$ at fixed $x$, or a convergence statement without a finite-size rate would each leave a gap.

## 1. No end loss

Take a shortest maximizer, hence simple. List its $k$ marked forward traversals. A cluster consists of four consecutive entries with total absolute variation of the three tail increments at most 64 in some one coordinate. We remove the additive 12 in ZC (2) for these endpoints.

A gap between a head and the next tail uses exactly the coordinate deficits in backward steps, by optimality. Neither first nor last internal gap can have a deficit. Removing the first or last mark respectively and connecting monotonically with the corresponding corner saves at least one backward step at the cost of at most one point. Even a tie shortens the walk since length equals $2m$ plus twice the backward count.

In one coordinate let $B$ sum negative parts over $l$ successive gaps and $P$ sum positive parts plus advances of intervening marks. For $l\ge2$, deleting the intervening marks gives $\min(B,P)<l-1$ by ZC (1). Every negative gap now has two neighbors. Applying this to both adjacent pairs forces both neighbors nonpositive and the intervening advances zero. Any inversion (earlier head beyond later tail) involving one or two gaps therefore lies in a triple with $P=0<B$. Longer inversions have $P<B$ on their own interval.

Take maximal intervals of at least three gaps with $P<B$ or $B\ge l-1$. For any proper maximal interval $B\le l-1$ by extending one gap. On the whole list $B\le k=l+1$ by nonnegative score. Hence $P\le l+1$ by deletion or $P<B$. The total tail variation is at most $4(l+1)$. Pool both coordinates and greedily retain disjoint mark intervals longest first. The union of all intervals has size at most three times the sum of retained sizes. For each retained size $u\ge4$, splitting consecutive fours gives at least $u/7-u/16$ clusters. Removing the union leaves a monotone list. Thus $G\le C J$ for the number $J$ of these selected disjoint clusters.

The crude count of ordered quadruples gives $\mathbb E G\le C m^5 h^8=C x^5h^3$: there are $O(m^2)$ first edges and $O(m)$ choices per subsequent edge after choosing the constrained axis. This suffices for $x$ below any fixed cutoff. Exactly four marks give strict gain on $H_m=2m[\binom{m+2}4+2\binom{m+1}4+\binom m4]\asymp m^5$ sets for $m\ge2$, by the cited count. Their probability $H_m q^4(1-q)^{2m(m+1)-4}$ gives the lower bound through $x=1000$. The cited finite switching estimate covers $x\ge1000$.

## 2. Local inputs and finite exceptional counts

Use a grid of side $d$ with patches extending from each lower corner minus $(4d,4d)$ to that corner plus $(6d,6d)$. Extend marks independently outside the square for the patch tests. Write $r=dh$, $\lambda=\sqrt{2q-q^2}$, $a=1/100$. For $r_0\le r\le2h^{-12}$, ZC §2 supplies the following tests. A patch is called exceptional if up to nine edits can make it fail. This has probability at most $Ce^{-cr^\xi}$ for absolute $\xi>0$.

* All endpoint pairs with displacement $(X,Y)$ have confined optimum at most $2\lambda\sqrt{X_+Y_+}+Cr^{1-a}$. If both increments are at least $d/4$, their monotone optimum is at least the leading term minus the error.
* Simple paths of at most $d$ steps collect at most $Cr$ forward marks.
* Among lists of at least $r/3$ distinct marked edges with tail travel at most **$2d$**, each list has at least one third of gaps with both absolute increments at least $\delta/h$.

The third uses a slight extension. In ZC §2.1 (4) put $s=h$ and $C_3=2$. For $k\ge r/3$ the cost $e^{2r}$ is at most $e^{6k}$. After removing up to nine edited entries from a failing list, at most 18 short transitions are lost. For large $r_0$ at least half of the remaining transitions are still short since initially more than two thirds were short. Travel cannot increase. Each short transition in the weighted sum costs $C h^2(\delta/h+1)/h\le C'\delta$ for $h\le\delta$. Thus for length $k'$ remaining, the union bound costs at most $C r^2 e^{2r} C^{k'}\delta^{(k'-1)/2}$, summable with exponential decay for small fixed $\delta$. The second test extends to $2d$ steps by splitting in two.

Let $Y_d$ maximize the number of distinct exceptional patches encountered within a fixed multiple of $d$ along a walk of length at most $4m$ from zero. For $m/d\ge1/4$,
$$
 \mathbb E Y_d\le C(m/d)e^{-cr^\xi}. \tag{B}
$$
Indeed ZC (10) bounds this by $C(1+(m/d)e^{-c_1r^\xi})$. Its proof uses independent residue classes and the local exceptional probability, still valid here. A union count over all reachable patches bounds the same expectation by $C(1+m/d)^2e^{-c_2r^\xi}$. Split at $m/d=e^{c_2r^\xi/2}$ to obtain (B).

## 3. A tree with variable root length

Let $d_0=\lceil r_0/h\rceil$ and $d_j=2^j d_0$. At level $j$ allow all lengths $d_j\le l\le 2d_j$ including both endpoints. A root of dyadic length takes the larger eligible level. At positive levels bisect in step time by floor and ceiling and assign both children to the preceding level, including a child at its upper endpoint. Use the patch of the starting point at that level. All subwalks lie in the parent patch.

Throughout the descent a passing or failing test refers to the current, unedited configuration. The nine-edit exceptional event is used for probability and preimage bounds only.

Suppose a root has both increments at least $3l/8$. As in ZC §4, along any branch of passing patches both increments stay at least $l/4$ and each such segment scores at least $r/3$. For unequal halves the details are as follows. A balanced segment with a passing patch has at most $Cr$ backward steps by monotone comparison and the forward count. For $v=(X-Y)/l$ its score is therefore at least $\lambda l\sqrt{1-v^2}-Cr^{1-a}$ since $h=O(r^{-a})$. The parent patch bounds each child above by $\lambda l_i\sqrt{1-v_i^2}+Cr^{1-a}$, also for negative increments, using $4X_+Y_+\le l_i^2-(X-Y)^2$ at child length. The length proportions are at least $1/3$. Strong concavity gives $|v_i-v|\le Cr^{-a/2}$. The sum down a branch is less than $1/12$ for large $r_0$. Each child has at most the parent's backward count, so its signed displacement sum divided by length is at least $1-Ch$. Together with $|v|\le1/4$ at the root these give the asserted balance.

Follow each selected cluster's step midpoint, stopping at level zero or immediately before the chosen child's patch fails. The stopping segment contains a monotone mark-free gap spanning both coordinates by at least $\delta/h-1$. Indeed the third test supplies many large gaps, and each negative large increment costs at least $\delta/h$ backward steps, leaving a positive pair for small $h$. A positive gap rectangle has no internal mark by optimality. It contains a full box of the fixed grid of disjoint vertex boxes of side $\lfloor\delta/(10h)\rfloor$, discarding short end groups. All four cluster edges lie within $O(d_j)$ of this box: a span longer than twice the segment length plus two would contain the whole segment and contradict its score. At positive stopping levels a failing child patch is also within $O(d_j)$.

The ZC §6 counting argument gives for the number assigned to level $j$
$$
 \mathbb E X_j\le C r_j^5 h^3\mathbb E Z_j,\qquad r_j=h d_j,
$$
where $Z_j$ counts boxes visited by a new deterministic shortest optimum and, for $j>0$, near an exceptional patch one level down. Erase the four marks and insert five ordered marks in the empty box. The old rerouting increases score by at least one, so every new optimum visits the box. There are at least $c h^{-10}$ insertions, at most $C d_j^5$ preimages per resulting configuration and box, and probability ratio $(1-q)/q$. The box identifies all five inserted marks. Specifying the four erased edges recovers the old configuration, hence its deterministic walk and the cluster. The root length may depend on the old walk without additional multiplicity. Undoing nine edits witnesses the exceptional patch.

For walks of length at most $4m$, the bottom count is $O(1+x)$ by splitting into box-length pieces. At higher levels (B) gives $\mathbb E[Z_j\,;\,\mathrm{length}\le4m]\le C x r_j e^{-c r_j^\xi}$ by counting $O(r_j^2)$ boxes per exceptional child. Longer new optima have probability at most $C e^{-cx}$ by ZC §3 and (4). They add at most $C x^2 e^{-cx}$ at each level by the total box count. Since $r_j\le 4x$, the dyadic sum of all these costs after multiplication by $C r_j^5 h^3$ is $O(xh^3)$ for $x$ above a sufficiently large constant.

## 4. Starting the tree

For large $x$ and $m\le h^{-13}/4$ use the entire walk as root. Except with probability $C e^{-cx}$ it has at most $C x$ forward marks and length at most $4m$ (ZC §3). Its length then equals $2m+O(x)$, so it satisfies root balance. There are at most three possible root levels, with $r_j\asymp x$ in the permitted range.

We cannot simply pay the failure probability. For each possible quadruple of edges condition on their being marked. Failure of a root test in any of those levels then has probability at most $Ce^{-cx^\xi}$ by robustness. Failure of length or count control is exponentially rare under this conditioning too: the maximum number of marks on any simple path of length at most $4m$ increases by at most four on forcing the edges. Use (4) with a larger constant, and split longer paths into $4m$-step pieces as in ZC §3. Hence all discarded cases together cost at most $C m^5h^8 e^{-cx^{\xi'}}=O(xh^3)$ for some $\xi'>0$, by §1.

For $m>h^{-13}/4$ take the dyadic top length $n=d_J$ first exceeding $h^{-8}$, and $R=nh$. We need a finite form of the top direction argument. Put $\gamma=\lim_M \mathbb E U_M/(2M)$. For prescribed feasible displacement and exactly $n$ simple steps in the plane let $V$ be the optimum and $s$ the sum of displacement coordinates. Define $\beta=\max_{s>0}\mathbb E V/s$. We have $0\le\beta\le\gamma\le Ch$ by positive-direction paths, the coordinate-swapped concatenation of ZC §3 and (4). For $s\le0$, $\mathbb E V\le CR-n/2\le\beta s$ for small $h$.

The capped skeleton argument of ZC (7) implies
$$
 0\le\gamma-\beta\le C\sqrt{h\log(2n)/n}.
$$
Indeed break a length at most $4M$ at every $n$ steps, specifying cut vertices and total length. The number of skeletons has log at most $\log(4M+1)+(8M/n)\log(2n+1)$. On each skeleton cap its forward marks at $K=\lceil CMh\rceil$ before subtracting backward cost. Its expectation is at most $2M\beta+2n$ by the block definition, even without independence. The log moment bound (7) is $Kt^2/2$ after centering, so the expected maximum costs an additional $\sqrt{2K\log\mathcal N}$. Outside the high probability event one loses at most $2M$ since a monotone skeleton is available. Divide by $2M$ and take the limit. Conversely repeat a maximizing displacement and its coordinate swap $\lfloor(m-6n)/s\rfloor$ times with monotone padding at each end as in ZC (6). Thus $\mathbb E U_m\ge 2m\beta-Cnh$.

A full block with one increment below $3n/8$ is skew. At this top size the mean deduction in ZC (6) still applies: $R\asymp h^{-7}$ makes $n e^{-cR^\xi}=o(R)$ and $\gamma\ge\lambda-o(h)$ by the monotone lower test. Applying the same skeleton inequality with deduction $cR$ per skew block yields
$$
 cR\,\mathbb E J_{\rm skew}
 \le C\left[m\sqrt{h\log(2n)/n}+n+
 \sqrt{mh(\log(4m+1)+(m/n)\log(2n+1))}+m e^{-cmh}\right]
 \le C' m h^4 .
$$
As in ZC, count skew blocks only on the controlled length and mark event, whose complement costs $O(m e^{-cx})$. Here $n=O(h^{-8})$, $m>h^{-13}/4$ and $\log m/m$ decreases in this range. On passing patches each skew block costs only $O(R)$ clusters by the forward count. Failing top patches cost at most $C n^2\mathbb E Y_n$ even with revisits by simplicity, hence $O(mh^4)$ by (B). Top cuts and the incomplete end cost at most $4m/n+1+n=O(mh^4)$. The remaining blocks are eligible roots. Section 3 finishes the uniform upper bound since $xh^3=m h^4$.

## Reproduction

The accompanying [finite check](check.py) and [output](check_output.txt) test the endpoint argument and the four-mark coefficient. They do not verify the earlier local shape estimates or the asymptotic proof. [Research log](log.md). OpenAI Codex assisted with comparisons, proofs, code and drafting.
