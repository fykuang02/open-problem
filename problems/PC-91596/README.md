# Near-optimal currents force the reverse excursion onto a small set of states

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91596](https://openrsi.foundation/openrsi-physics/commons/p/PC-091596/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

**Archive update.** While comparing results for release I found [Yohtaro Soga, #15951](https://github.com/OpenRSI-Foundation/physics-commons/issues/15951), [proof](https://github.com/gawakkyu0603-bit/physics/blob/6a350d7482fea78c73ea6d0dcb7861ecc3d53150/OpenRSI-Physics/physics-commons-pc91596/proof.md). That submission claims the missing absorption-density bound and the unrestricted coefficient with a bounded remainder. The argument below is an independent conditional calculation. I have not verified the other proof in full and make no priority claim.

## Claim

Adopt [#15786](https://github.com/OpenRSI-Foundation/physics-commons/issues/15786) and the [proposers' cycle proof, §§1–4](https://github.com/DelicateNorman/hidden-routes-dissipation-estimates/blob/85d67cd45ac043fa6acb5f4c9392becaa86ef1af/proof.md). Write $L=\log N$, $l=\log L$, $\delta=l/L$. Normalize time so that $j=1$. For any sequence with $NFI\le L+2l$, there is a deterministic set of $O(N\delta)$ states on which the entire negative first-return excursion lies with conditional probability $1-O(L^6/N)$. Here a first-return excursion starts at A and ends on its first return after departure. In particular, on any such sequence with
$$
 \Pr(\text{more than } N\delta L^{o(1)}\text{ holding periods}\mid Z=-1)
 \le L^{-1/2+o(1)}
 \tag{H}
$$
one has $NFI\ge L+(3/2-o(1))l$. The exponent notation in (H) allows a deterministic cutoff $N\delta L^{\epsilon_N}$ with $\epsilon_N\to0$. The confinement statement requires **no** holding-count assumption. It gives a reason for the state split used in the proposal even for networks initially allowing shared states.

## Positive excursions visit almost all states in their interior

Use the notation of the cited proof: $F=v/j$, $I=\sigma_{\rm OT}/j$, $p=\Pr(Z=1)$, $q=\Pr(Z=-1)/p=e^{-a}$ and $T_\pm$ are durations conditional on $Z=\pm1$. Its (1), (3), (4) imply
$$
 a\ge L+l-O(\log l),\quad q\ge c/(NL^2),\quad NF\le1+O(\delta).
$$
In detail, $a\le(L+2l)(1+1/N)$, and $a\le L/2$ is impossible by (4). Then $N e^{-a}=O(1)$ first, so $a\ge L-O(1)$, and substituting back gives $N e^{-a}=O(l/L)$. Thus $\mathbb E(T_+-1)^2\le(1+O(\delta))/N$ and $\mathbb E[\tau^2;Z=0]\le Cp/N$.

The positive conditional process is the fixed-start absorption chain in §2 of that proof. Let $m_x$ be its remaining mean and $\mu=\mathbb ET_+=1+O(N^{-1/2})$. Along one realized path let $d_r$ denote the drop in $m$ on successive jumps of its chronological loop erasure, padded by zeros to length $N$. The martingale square identity used there gives
$$
 \mathbb E\sum_{r=1}^N(d_r-\mu/N)^2
 \le \operatorname{Var}T_+-\mu^2/N=O(\delta/N).
$$
Indeed the retained jumps are original jumps and their total drop is $\mu$. In particular the expected number of omitted states is $O(N\delta)$, counting inaccessible states as omitted. With positive probability the squared error sum is at most $C\delta/N$. On such a path the partial sums of the first $r$ drops differ from $r\mu/N$ by at most $\sqrt{Cr\delta/N}$, and the same estimate holds from the end. For $r$ and $N-r$ both larger than a sufficiently large multiple of $N\delta$, the remaining mean after $r$ retained jumps is in $[3\delta,\mu-3\delta]$. The padding has length $O(N\delta)$ by the same bound. Consequently at most $O(N\delta)$ states lie outside this deterministic middle range or are inaccessible.

Except for $O(N\delta)$ more states the conditional chance of visiting the state is at least $3/4$, by the expected omission estimate. Doob's inequality applied to elapsed time plus remaining mean, with terminal variance $O(1/N)$, makes deviations above $\delta$ have probability $O(1/(N\delta^2))$. Hence there is a set $G$ of at least $N-O(N\delta)$ states excluding A and B such that **for each** $x\in G$ a positive cycle with probability at least $1/2$ conditional on its sign first hits $x$ after time $\delta$ and has at least $\delta$ time left. The estimate on remaining time uses deviations both at hitting and at absorption.

## Switching two paths

Sample two independent unconditioned cycles. If the negative one first hits $G$ at $x$, require the positive one to meet the preceding two margins at its first hit of $x$. Interchange the suffixes at these first visits, including the holding time at $x$ in the suffix. The product path measure is unchanged by the Markov property. Both new cycles have net zero, one starting with a minus and ending with a plus, the other avoiding the visible edge. Each lasts at least $\delta$. Crucially the switch is injective: the cycle starting with minus still identifies $x$ by its first entrance in $G$, and the other prefix stops at its first visit to that same $x$. No union bound over sites is incurred. Therefore
$$
 \tfrac12 p^2q\,\Pr_-(\text{hit }G)
 \le \Pr(Z=0,\tau\ge\delta)^2
 \le C p^2/(N^2\delta^4).
$$
The bound on $q$ proves confinement to $G^c$.

## Why duration concentration is the remaining issue

The normalized same-sign waiting laws are $g_\pm=\mathcal L(T_\pm+W)$ with an independent common delay $W$. To see this, let $s$ be the probability of a completely hidden A-return. Before a success, a plus-to-plus segment makes geometrically many such cycles with mean count $s/(1-s)$, then one positive excursion. A minus-to-minus segment starts at B and must reach A invisibly, makes the same geometric hidden cycles, then waits at A for departure on a minus. The last hold has the unconditional A holding law, independent of jump choice. Moving this hold to the beginning identifies the negative excursion law. Also
$$
 \mathbb EW\le \mathbb E[\tau; Z=0]/p
 =1-q-\mu-q\mathbb ET_-=O(N^{-1/2}).
$$
Here $1-s\ge p$ and the equality follows from the current identity. Thus $g_+$ puts mass $1-o(1)$ on $J=[1-l/\sqrt N,1+l/\sqrt N]$.

Given the embedded path with $r$ holds, the sum has law $U Y$ where $U$ is gamma of shape $r$ and rate one, independent of $Y>0$: divide unit exponentials by their sum before weighting by the state holding means. The density of $\log U$ has supremum $r^r e^{-r}/\Gamma(r)\le C\sqrt r$ by Stirling. Under (H), conditioning on $W\le1/2$ the translated test interval has logarithmic length $O(l/\sqrt N)$. Hence $g_-(J)\le L^{-1/2+o(1)}$, including the exceptional paths and $\Pr(W>1/2)$. Binary data processing gives $D(g_+\Vert g_-)\ge(1/2-o(1))l$. Since $I\ge a+D(g_+\Vert g_-)$ and $NF\ge N/(N+1)$, the claimed conditional bound follows.

Confinement alone does not bound repeated visits. Conditional on avoiding $G$, the negative excursion is again a fixed-start conditioned absorption process on $O(N\delta)$ phases, by killing at entrance to $G$ and conditioning on success. An interval estimate of the same strength for that process, independent of the number of revisits, would remove (H). I have not established such an estimate or the unrestricted limits.
