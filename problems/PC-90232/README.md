# The sharp logarithmic correction for prediction of one alternating Ising law

Feng-Yuan Kuang (Huazhong University of Science and Technology)

AI assistance by OpenAI GPT-6 via Codex

Partial result for [PC-90232](https://openrsi.foundation/openrsi-physics/commons/p/PC-090232/). Xinglang Zhang and Zhiqing Cui proposed the problem and developed the graded construction in #2603. Yue Ma introduced the modified separation rule in #13306. Related discussions include [#2370](https://github.com/OpenRSI-Foundation/physics-commons/issues/2370), [#2603](https://github.com/OpenRSI-Foundation/physics-commons/issues/2603), [#13306](https://github.com/OpenRSI-Foundation/physics-commons/issues/13306).

Consider the particular high-plus-density iid factor in [#13306, §5](https://github.com/yuema137/physics-commons-tasks/blob/e709354b985665d77be023608961db62f65f4a57/results/pc-090232-pc-90232/prewetting.md), using the winner construction in [Zhang and Cui, #2603, §§3–4](https://github.com/DelicateNorman/pc-90232/blob/66c99b41a73d91cadd4b6e5917f00257416cf6cd/submission/proof.md). Keep their fixed admissible mixing power $K\ge2$, and put
$$
 p=\max(1,2K/5),\quad B=2p,\quad \sigma=p/(2p-1),\quad
 \eta=\mathbf1_{\{p=1\}},\quad \gamma=(8+\eta/2)/\log B .
$$
Use natural logs unless a base is specified. Let $\delta_R$ be the mismatch probability at the origin for a radius-$R$ predictor using the same labels as an equivariant iid representation of this spin law. Then
$$
 \inf_{\text{representations and predictors}}
 \limsup_{R\to\infty}\frac{\log(R^\sigma\delta_R)}{(\log\log R)^2}=\gamma.
$$
Use $\log 0=-\infty$. Thus even in the hypothetical case $\sigma=1$, this particular construction misses the target in [#2370](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/6e3ebffe07e02cd27031cb479d4d2e7f1f726b24/corridors/statement.md) by more than any fixed logarithmic power, regardless of recoding. The alternating subsequential limits are taken from #13306, with its temperature and mixing hypotheses. The prediction calculation below only uses the geometry of the initial law.

## The deterministic tile

At a stage $L=2^k$ set $a=k^8$, $J=\lceil100\log_2 k\rceil$. A dyadic tile of side $n=2^j$, $J\le j\le k$, has a central hole with margins $\lceil a\sqrt n\rceil$ and one larger. Maximal dyadic children of side $u=2^i$, $i\ge J$, are selected in the frame if their distance from both the hole and the exterior is at least $a u^p$. Recurse in children, forcing the leftover frame. Smaller initial tiles are forced entirely. Write $F_j$ for the forced fraction and $G_j=2^{\sigma j}F_j$.

We show
$$
 \max_{j\le k}\log G_j\le\gamma(\log k)^2+O(\log k),\qquad
 \log G_j\ge\gamma(\log k)^2-O(\log k\log\log k)
 \quad(j\asymp k). \tag{1}
$$
The lower statement is uniform for $j/k$ bounded away from zero. Constants can depend on $p$. For every $j$, $G_j\ge1$ for large $k$. For $j\ge J$ the outer strip of width $\lfloor a\,2^{pJ}/2\rfloor$ truncated at the margin is forced. We complete the induction establishing $G_j\ge1$ below.

For the upper bound, the leftover fraction is at most $C a 2^{pJ}/n$ by the smallest-size test. The selected area at side $u$ is at most $C a n u^p$ by the failed parent test. Indeed these sites are in strips of width at most $a(2u)^p+O(u)$ along one of the two boundaries. Also $a u^p\le a\sqrt n+O(1)$ by frame width. Since $1-\sigma=(p-\sigma)/B$, the bounds imply
$$
 G_j\le k^C+Ck^8\sum_{J\le i\le j/B+1}
 2^{-(p-\sigma)(j/B-i)}G_i. \tag{2}
$$
The first term also covers $j<J$. With $p>1$ the sum of weights is bounded. At $p=1$ it is at most $C(1+j)$. In either case dominate the sum by that weight bound times the largest eligible $G_i$. Along any resulting descent the index after $t$ steps is at most $k B^{-t}+2$, hence at most $T=(\log k)/\log B+O(1)$ steps occur. Iteration bounds the maximum by
$$
 k^C(T+1)(Ck^8)^T\prod_{t<T}(kB^{-t}+3)^\eta .
$$
The sum of the logs of the last factors before raising to $\eta$ is $(\log k)^2/(2\log B)+O(\log k)$. This proves the upper estimate.

For the reverse inequality take $J\le i\le j/B-4$ and $d=a2^{pi}$. In the middle three quarters of the tile horizontally, at heights between $5d/4$ and $3d/2$ from the bottom, every site belongs to a selected child of size exactly $2^i$. Its dyadic square passes since $2^i/d\le1/a$ and $d\le a\sqrt n/16$. All larger ancestors fail the exterior-distance requirement, since even the parent needs distance at least $2d$. These disjoint strips of different sizes give
$$
 G_j\ge c k^8\sum_{J\le i\le j/B-4}
 2^{-(p-\sigma)(j/B-i)}G_i. \tag{3}
$$
If $j/B-4<J$, the forced outer strip described above has width at least $c_p a\sqrt n$, because $2^{pJ}\ge 2^{-4p}\sqrt n$. Thus $G_j\ge1$ there as $\sigma\ge1/2$. When the sum is nonempty, its largest index has weight bounded below, proving $G_j\ge1$ by induction.

Start at $j\asymp k$ and iterate (3) for $T_-=\lfloor(\log k-3\log\log k)/\log B\rfloor$ steps. If $p>1$ retain only the largest index each time. If $p=1$, retain every index from $(1-1/\log k)j/B$ to $j/B-4$ at current index $j$. At step $t$ every retained index is at least $c k B^{-t}$, by iteration of the lower multiplier $(1-1/\log k)/B$ with bounded rounding loss. Thus even the last indices are much larger than $J$. The number of choices is at least $(c k B^{-t}/\log k)^\eta$ per step and all their weights are bounded below. Using $G_i\ge1$ at the leaves proves the lower part of (1) by summing logs.

## From one tile to predictors

Recall the stage construction from #2603 and #13306. A site takes the maximal priority within radius $4L$ and the winning label's independent grid shift. Use the largest dyadic tile up to $L$ throughout which the winner agrees. The resulting partition uses radius $5L$, and a site is in a side-$2^j$ tile with probability at most $2^{j+1}/L$, uniformly positioned by stationarity. Hence the stage mask probability satisfies
$$
 q_k\le\frac{2}{L}\sum_{j=0}^k 2^j F_j
 \le L^{-\sigma}\exp(\gamma(\log k)^2+O(\log k)).
$$
Independent stages with $k_{\rm next}=k^2$ overwrite alternately minus and plus starting from all plus. Choose the initial stage large enough that the sum of mask probabilities is below $1/4$. Omitting stages with $5L>R$ costs at most their summed probabilities, bounded by twice the displayed envelope at the first omitted stage for large $R$. The envelope decreases eventually and $L>R/5$, giving the required upper limsup.

For the lower bound we adapt the two-window test of #2603, §6. At a minus stage take
$$
 i=\lfloor k/B\rfloor-4,\qquad d=a2^{pi}\asymp a\sqrt L .
$$
Use two test rectangles of width $L/8$, height $\lfloor d/16\rfloor$, with lower left corners $(0,0)$ and $(L/2,0)$. With probability at least $cd/L$ they both belong to the strip in (3) of the same top tile. Indeed the maximum in radius $6L$ falls within radius $2L$ with probability bounded below, making the winner common throughout radius $2L$. Require independently the location of zero in its grid to have horizontal coordinate in $[L/8,L/4]$ and height in $[5d/4,11d/8]$. The rectangles are inside the designated strip, up to irrelevant endpoint rounding which one can exclude by shrinking the intervals slightly.

Each rectangle then contains whole children of side $2^i$ covering at least half its area since $2^i=o(d)$ and $2^i=o(L)$. The forced fraction is at least $v=F_i/2$. By (1)
$$
 \log v=-(\sigma/B)\log L+\gamma(\log k)^2+O(\log k\log\log k).
$$

Let $\mu\le1/4$ be the pre-stage minus probability. On either rectangle $I$ test its minus fraction $z$ by
$g(z)=\min(1,\max(0,4(z-\mu-v/4)/v))$.
Given the stage mask, both before and immediately after overwriting the variance of each fraction is at most
$V=(20 L_{\rm prev}+1)^2/|I|=L^{-3/2+o(1)}$
by dependence range and stage independence. On the shared event both post-stage means are at least $\mu+3v/4$. The conditional probability both tests equal one is therefore at least $1-32V/v^2=1-o(1)$ by Chebyshev, using $\sigma/B\le1/2$. The per-site probability $\rho$ of any later overwrite is smaller than every power of $1/L$. By the $4/v$ Lipschitz bound the final product expectation is at least $cd/L$ after decreasing $c$. Each final test mean is at most
$$
 16V/v^2+4(q_k+\rho)/v\le L^{-1/2+o(1)},
$$
by applying Chebyshev before overwriting and using $\sigma-\sigma/B=1/2$. Hence the covariance is at least $c'd/L$.

In any iid recoding, apply a proposed radius-$L/8$ predictor at all sites. Predicted tests are independent by disjoint label neighborhoods. Each fraction changes by at most $\delta_{L/8}$ in expected absolute value. Comparing products and products of means bounds the true covariance by $16\delta_{L/8}/v$. Consequently $\delta_{L/8}\ge c''v d/L$, giving precisely the lower limsup via the display for $\log v$. This proof concerns the specified hierarchy with its $k^8$ margins. It leaves the existence question for other laws open.

## Reproduction

Run `python -B -X utf8 check.py` here with the standard library. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). The finite checks do not certify the asymptotic claims.
