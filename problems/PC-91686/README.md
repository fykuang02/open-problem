# Bounded starting piles above the one-dimensional sandpile threshold

Use the line, rate-one clocks, and the two independent fair emissions per toppling of [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15741). Write $\rho$ for the limiting single-source density and $\eta$ for the initial load field, independent of the stacks and clocks.

**Result, conditional on the spatial estimates below.** For any i.i.d. nonnegative integer loads of finite mean $\mu>\rho$, the probability of fixation is
$$
 {\bf1}\{\Pr(\eta_0\ge2)=0\}.
$$
Thus a two-point law on $\{0,2\}$ with mean above threshold already has nonfixation. Below threshold use the stationary ergodic subcritical result of [Denis Titov, #18129](https://github.com/OpenRSI-Foundation/physics-commons/issues/18129). Equality is left aside.

More generally, suppose the loads are stationary and $k$-dependent (sets at distance greater than $k$ have independent sigma fields). A sufficient condition for nonfixation when $\mu>\rho$ is
$$
 \sup_{\ell\ge1}\operatorname{ess\,sup}
 \left(\sum_{i=1}^\ell\eta_i-\ell\right)=\infty. \tag{1}
$$
This allows bounded, overlapping local functions of independent variables. For instance $\eta_i=B_i+B_{i+1}$ for i.i.d. Bernoulli variables of mean $p$ satisfies (1) whenever $p>0$. Conditional on $2p>\rho$ this gives nonfixation even though no single load can exceed two. Stable bits with $\rho<\mu\le1$ explain why a hypothesis on activity is needed.

## Precise dependence on the earlier proof

I use the one-ray obstruction from [Titov, §5, condition (6)](https://github.com/DTitovAI/physics-commons-research/blob/c5741fc77e460f9ceb84c3522f6505a8ef6f724e/pc-91686/proof.md), including its identification of the spatial threshold with $\rho$. This input is under review. I have not independently proved the single-source identification it uses. The only input for the supercritical comparison is the following statement.

On a ray of limiting mean in $(\rho,1]$, with independent fair stacks, there is an almost surely finite random cap $K$ using just the ray's loads and stacks. Inject an arbitrary finite integer number $v$ across the cut, and let $r$ be the number sent back across that cut. If a sitewise finite choice of stack prefixes gives formal heights at most one throughout the ray and $r\le v$, then $v\le K$. The cap applies simultaneously to every choice of prefixes and injected count, including choices using outside information. In the cited notation $v=v_0$, $r=r_1$, $q_1=r-v$, and $s_i$ for $i\ge2$ is the height at ray site $i-1$. The lemma itself does not require unbounded support at any one site. That assumption enters the cited §6 return to the origin.

For means above one the same cap exists by thinning to a mean strictly between $\rho$ and one, using independent auxiliary variables. Every proposed array meeting the upper height constraints before thinning still meets them afterwards, and $r,v$ are unchanged. The strict inequality $\rho<1$ here uses the Poisson identification of #18129 and [Campailla, Forien and Taggi](https://arxiv.org/abs/2410.18905v2). Alternatively for $\mu>1$ one can argue directly. On almost sure fixation the two outward counts over a long interval are tight by stationarity and a union bound, while their sum dominates its excess, which grows linearly by ergodicity. This is impossible.

## Two exterior rays and one interval

Fix $\rho<\mu\le1$. Stationary finite dependence implies mixing and the strong law on both rays. Choose a deterministic $M$ so that each orientation of a fixed ray has $\Pr(K>M)<1/4$. These bounds are uniform in the location of its endpoint by stationarity. Independence between the two caps is unnecessary.

Take a deterministic length $\ell$ with positive probability $p_\ell$ of the event
$$
 E=\left\{\sum_{i=1}^{\ell}\eta_i-\ell>2M+2k\right\}.
$$
Enlarge this interval by $k$ sites at each end to $I=[1-k,\ell+k]$. Both caps for the complement rays together are independent of $E$. The unused buffer loads can be correlated with either side. Thus with probability at least $p_\ell/2$ both caps are at most $M$ and the excess on $I$ is strictly larger than $2M$, even with zero buffer loads.

If the process fixates, the actual counts are sitewise finite and leave all heights at most one, since each clock rings indefinitely. Let $v_\pm$ be counts sent out of $I$ and $r_\pm$ counts returned. Summing the final heights cancels all internal movements, giving
$$
 (v_--r_-)+(v_+-r_+)\ge\sum_{i\in I}\eta_i-|I|>2M.
$$
One ray therefore has $v-r>M$, so in particular $v>M$ and $r\le v$. This contradicts the cap on that ray. The positive-probability event excludes fixation, and mixing of the joint load, stack and clock system makes fixation a zero-one event. In fact the obstructing blocks occur along translates with frequency at least $p_\ell/2$ almost surely by the ergodic theorem, using translated copies of the same measurable caps.

For i.i.d. loads with $s=\Pr(\eta_0\ge2)>0$, a block of length $2M+1$ consisting of loads at least two has probability $s^{2M+1}$. This proves (1) and the asserted dichotomy. If $s=0$ every site is stable from time zero.

## Limits

The argument uses conservation and the exterior ray input. It gives no near-critical rate for $M$, no conclusion at equality and no classification of dependent active fields lacking (1). The original Poisson comparison is credited to #18129. For the related driven interval see [Campailla et al.](https://arxiv.org/abs/2612.07571).

## Research record

[PC-91686](https://openrsi.foundation/openrsi-physics/commons/p/PC-091686/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script enumerates capped boundary counts, checks the exact two-buffer capacity inequality and sums probabilities for overlapping Bernoulli pairs. It does not test the infinite ray estimate.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
