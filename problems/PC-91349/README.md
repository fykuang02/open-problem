# A logarithmic budget for late finite spin changes

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91349](https://openrsi.foundation/openrsi-physics/commons/p/PC-091349/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

For Xiaotian Li's [#13176](https://github.com/OpenRSI-Foundation/physics-commons/issues/13176) use the notation of 曹皓玮's [proof of #14646](https://github.com/gitchw/physics-commons-contributions/blob/b5119af7a39bef440c7c2dec65df035159a01b6f/pc91349/proof.md). Let $\tau_k$ be the time of actual change $k$, infinite if absent. Fix $s>0$ and let $B$ prescribe exactly $k-1$ changes through $s$, their ordered disjoint nonempty open time intervals in $(0,s)$ and the sign at $s$.

If fixation has positive probability, write $f(t)=\Pr(B,t<\tau_k<\infty)$. Then

* whenever $f(t)=O(t^{-1-\delta})$ for any $\delta>0$, we have $\int_1^T t f(t)\,dt\ge c\log T$ for all sufficiently large $T$, for some $c>0$,
* unconditionally under the same fixation hypothesis,
$$
 \mathbb E\left[{\bf1}_{B,\tau_k<\infty}
 \frac{\tau_k^2}{\log(e+\tau_k)\log\log(e^e+\tau_k)}\right]=\infty ,
$$
with the integrand defined as zero when the indicator vanishes.

The previous positive limsup of $t^2f(t)$ allows isolated spikes too sparse to imply either statement. We retain its bootstrap construction but compare a single growing nucleus directly with the probability of absence of opposite seeds. The key is keeping the costs as sums over scales.

## Inputs and line bound

Reduce $\delta$ to lie in $(0,1)$. We use §§2–3 of [#14646](https://github.com/OpenRSI-Foundation/physics-commons/issues/14646). Its increasing field $X$ of persistent spins with an initially protected neighbourhood has mean $p>0$ and is positively associated. Its sign-reversed copy on the same process has the same law. A cube internally spanned by $X$ under three-neighbour bootstrap growth cannot contain a reversed seed, by the repeated schedule argument. The prefix resampling (4) and Poisson approximation (3) there provide local $[0,1]$ approximations within sup radius $2^i$ of mean absolute error bounded by
$$
 d_i=C f(2^i/100)+C e^{-c_0 2^i}=O(2^{-(1+\delta)i})
$$
for $i\ge0$, adjusting constants on initial scales.

For any bounded field in $[0,1]$ of positive constant mean with analogous approximation errors $a_i$, define
$$
 (La)_i=2^{-3i}\left(1+\sum_{r=0}^i 2^{3r} a_r\right).
$$
The probability a coordinate segment of length comparable to $2^i$ has average below half its mean is $O((La)_i)$. Indeed in the sixth centered moment of the average group tuples by largest nearest-other-entry distance. At distance in $[3\cdot2^r,6\cdot2^r)$ one entry becomes independent of the rest upon local replacement at scale $r$. Centering the replacements and telescoping costs $O(a_r)$. All entries have another within $6\cdot2^r$, so the forest count of §4 gives $O(2^{3i+3r})$ tuples (at most three components). Bounded distances cost $O(2^{3i})$ tuples. Take segment lengths at most $2^{i+1}$ so $r\le i$. In particular for $0<b<3$,
$$
 \sum_{i=0}^m2^{bi}(La)_i\lesssim 1+\sum_{r=0}^m2^{br}a_r. \tag{1}
$$

## One nucleus

Write $u=Ld$. Use the planar growth weights $G$ from §5 of [#14646](https://github.com/OpenRSI-Foundation/physics-commons/issues/14646). These multiply a fixed full seed square by the infimum of capped side averages $\min(1,2\,\mathrm{average}/p)$ over larger concentric shells without corners. Their means are positive by association since $\sum_i 2^i u_i<\infty$ permits a sufficiently large starting square. Positivity certifies two-neighbour filling of every larger centered square by extending each side from one seed. Truncate at radius $2^{i-1}$ and replace retained variables at the same radius. By the Lipschitz bound on capped averages, local errors are bounded up to a constant by
$$
 a_i= 2^i d_{i-1}+\sum_{r\ge i-1}2^r u_r\quad(i\ge1),
$$
taking $a_0=1$. Here the second cost bounds the omitted sides by the segment estimate, adjusting bounded scales by constants.

Grow a fixed full cube by successive single faces as in §6 of [#14646](https://github.com/OpenRSI-Foundation/physics-commons/issues/14646). For each face of short side $n\in[2^i,2^{i+1})$, require one positive $G$ along a central segment of length about $n/8$, and an $X$ seed in the central eighth of every row and column. These increasing events suffice by the centered square of radius $\lfloor n/4\rfloor$ followed by column and row extensions, with the previous layer supplying a third neighbour. The joint face failure probability is at most
$$
 C[(La)_i+2^i u_i]=O(2^{-\delta i}).
$$
Begin at a fixed size making every bound below $1/2$. Association of the face events with each other and the full initial cube gives spanning probability at side $2^m$ at least
$$
 c_1\exp\left[-C\sum_{i\le m}(2^i(La)_i+2^{2i}u_i)\right].
$$
On the other hand absence of reversed seeds even on one diameter line costs probability at most $C u_m=O(2^{-(1+\delta)m})$.

Take $m=\lfloor\delta j/2\rfloor$. The exponent sum must be at least $c_2 j$ for large $j$. By (1) with $b=1$, the first sum costs at most a constant times $1+\sum_{i\le m}2^ia_i$. In the tail part of $a_i$, indices $r\le j$ cost in total at most $C\sum_{r\le j}2^{2r}u_r$ by summing $2^i$ up to $r+1$. Larger indices cost $O(2^{m-\delta j})$. Applying (1) with $b=2$ gives
$$
 j\lesssim 1+\sum_{r=0}^j 2^{2r}d_r .
$$
Monotonicity of $f$ on preceding dyadic intervals proves the integral assertion.

Finally, finiteness of the displayed moment would imply the assumed power bound by Markov's inequality. Integrating the tail against the derivative of the moment function would then give a finite integral of $tf(t)/(\log t\log\log t)$ at infinity. Partial integration using the proved cumulative lower bound makes this integral diverge. This excludes fixation under a weaker integrability test, while leaving actual fixation undecided.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
