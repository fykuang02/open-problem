# PC-91693 · Uniform cuts on partial matchings and a logarithmic memory bound

**Partial result.** With $m=2n-1$ and both walk heights positive outwards as in [Xiaotian Li's proposal #15997](https://github.com/OpenRSI-Foundation/physics-commons/issues/15997),

$$
 a_n>0\quad(n\ge1),\qquad
 \liminf_{n\to\infty}(\log n)a_n>1/300.
$$

Here and throughout, logs are natural. I also give an equivalent conditional variance criterion for the conjectured constant lower bound. That stronger bound remains open. The argument is static and uses no fitted exponents. For the dynamics interpretation see [Wei, Section 2.3 and Conjecture 3](https://arxiv.org/pdf/2610.03730v2) and the [review of the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15997#issuecomment-8253517354).

[Zhang and Cui's proposal #2551 for PC-90261](https://github.com/OpenRSI-Foundation/physics-commons/issues/2551) already uses simultaneous weak records and conditional negative dependence for the question about opposite crossings. I credit those related ideas. The specific target here is a single crossing's covariance with the endpoint difference. The cut variance identity and the control of the four exposed ranks at a simultaneous record are key additions.

## 1. Conditioning that restores monotonicity

Read a walk as parentheses, opening on $+1$, matching each $-1$ with the most recent available opening if possible. Keep all matched pairs and denote the unmatched positions by $x_1<\cdots<x_k$ in one-based indexing. The words between consecutive unmatched positions and on the two ends are Dyck words, possibly empty. Indeed a matched pair cannot span an unmatched position. Unmatched steps consist of $s$ minuses followed by $k-s$ pluses. Conversely every $s=0,\ldots,k$ reproduces the matching. Thus given the matching the cut $s$ is uniform and the endpoint is $k-2s$.

The even edges are exactly $(i-1,j)$ from pairs $(i,j)$ with $i$ odd. In particular they stay fixed when the cut moves. Strict new minima including odd times occur at the unmatched minuses. The reversed walk measured from its endpoint has unmatched minuses at the reversed unmatched pluses. Consequently the left marks are 0 and the even $x_j$ with $j\le s$. The right marks are $x_j-1$ for odd $x_j$ with $j>s$. Here $x_j\equiv j\bmod 2$ by the Dyck decomposition.

Condition on the two partial matchings, denoted together by $\mathcal M$. Write $K=k_U+1,L=k_V+1$. The two cuts $s,t$ are independent uniform integers starting at zero, of range sizes $K,L$. For fixed matchings the crossing indicator $F(s,t)$ is increasing in $s$ and decreasing in $t$. Put $p=\mathbb E[F\mid\mathcal M]$. The conditional contribution to $a_n$ is

$$
 D=\frac{K\,\mathbb E_t\operatorname{Var}_s F
        +L\,\mathbb E_s\operatorname{Var}_t F}{\sqrt m},
 \qquad a_n=\mathbb E D.                                      \tag{1}
$$

Indeed on an increasing binary threshold of success fraction $v$ on $K$ equally likely ranks, the covariance with twice the rank equals $Kv(1-v)$ by summing the top $Kv$ ranks. Use the analogous bottom-rank sum with the negative sign for $t$. Each endpoint has conditional mean zero. The variance decomposition for independent coordinates (or Jensen applied to the variance of a conditional mean) gives

$$
 \frac{\min(K,L)}{\sqrt m}p(1-p)\ \le D\le\
 \frac{K+L}{\sqrt m}p(1-p).                                    \tag{2}
$$

In particular all matching contributions are nonnegative. Taking both matchings empty already gives strict positivity, since the cuts $(K-1,0)$ and $(0,L-1)$ give different outcomes.

One exact reformulation follows. The assertion $\liminf a_n>0$ holds if and only if $\liminf \mathbb E[p(1-p)]>0$. Equivalently the probability that independent resampling of both cuts changes the crossing stays bounded away from zero. In fact $K/\sqrt m,L/\sqrt m$ have bounded second moments and a positive limiting law with no atom at zero, as shown below. Apply Cauchy–Schwarz to the upper bound in (2) and exclude $\min(K,L)<\eta\sqrt m$ in the lower bound for sufficiently small fixed $\eta$.

## 2. A common unmatched step

Suppose an odd position $i$ is unmatched on both walks, with ranks $j,h$ respectively. Two rectangles of cuts have forced outcomes.

* If $s\ge j$ and $t<h$, then $F=1$. The bottom has right mark $i-1$. The preceding top unmatched step is at an even left mark, with 0 used if $j=1$. The intervening Dyck word connects that mark to $i-1$ by concatenating its primitive excursions.
* If $s<j$ and $t\ge h$, then $F=0$. All top left marks are before $i$ and all bottom right marks are at or after $i$. A matched pair can neither contain nor use $i$, so no edge can bridge the cut.

Thus $p\ge (K-j)h/(KL)$ and $1-p\ge j(L-h)/(KL)$.

To find such positions under the original uniform law, let $E_i$ be the event that step $i$ is an unmatched minus on $U$ and an unmatched plus on $V$. Put $N=n-1$, $i=2a+1$, $b=N-a$ and $q_d=4^{-d}\binom{2d}{d}$. The top prefix of length $2a$ must end at its weak minimum and the bottom suffix of length $2b$ must stay weakly nonnegative from its starting height. These tests have probabilities $q_a,q_b$ by reflection and reversal. The step signs contribute $1/4$. For $i'=i+2d>i$ one obtains

$$
 \Pr(E_i)=q_aq_b/4,\qquad
 \Pr(E_i\cap E_{i'})=q_a q_d^2 q_{b-d}/16.
$$

Indeed between the two prescribed steps on top, the intervening $2d-1$ steps must end at their weak minimum. This is sufficient since the first prescribed step was a new strict minimum. The bottom has the reversed condition. Each test costs $\binom{2d-1}{d}/2^{2d-1}=q_d$.

With $Z=\sum_{i\ {\rm odd}}\mathbf1_{E_i}$, the binomial series for $(1-x)^{-1/2}$ gives $\sum_{a=0}^N q_aq_{N-a}=1$. Thus

$$
 \mathbb E Z=1/4,\qquad \mathbb E Z^2=1/4+\tfrac18\sum_{d=1}^N q_d^2
 \sim \frac{\log n}{8\pi}.                                    \tag{3}
$$

## 3. Ensuring macroscopic ranks

For a word of length $u$, let $k$ count its unmatched positions. The number of matchings with $k$ such positions equals the number of nonnegative words ending at height $k$, by choosing cut zero. By reflection this count is

$$
 B(u,k)=\binom{u}{(u+k)/2}-\binom{u}{(u+k)/2+1}
       =\binom{u}{(u+k)/2}\frac{2(k+1)}{u+k+2}
$$

on the allowed parity. Under the uniform walk $\Pr(k)=2^{-u}(k+1)B(u,k)$. Under conditioning to stay nonnegative, the probability is $B(u,k)/\binom{u}{\lfloor u/2\rfloor}$. Reversal with sign change gives the same conditional law for a walk ending at its weak minimum. Under these two laws $k/\sqrt u$ tends respectively to densities

$$
 g(x)=\sqrt{2/\pi}\,x^2e^{-x^2/2},\qquad r(x)=xe^{-x^2/2},\qquad x>0.
$$

Indeed Stirling's formula on any compact positive interval gives the displayed densities times the mesh $2/\sqrt u$ with relative error tending uniformly to zero, and each density integrates to one. For the second moment needed above use $k=W_u-2\min_{0\le i\le u} W_i$ and the $L^2$ maximal inequality for the walk.

On $E_i$, the four disjoint prefix and suffix pieces are conditionally independent. In each walk the prefix and suffix have respectively $j-1,K-j-1$ unmatched positions on top or $h-1,L-h-1$ on bottom. Indeed no matching can cross the common step. The top prefix and bottom suffix have the conditioned law with limiting density $r$, the other two have limiting density $g$.

Set $w=(2-\sqrt3)/4$. Count in $Z_*$ only those $E_i$ with $a/N\in[w,1-w]$ and all four unmatched counts between $3/5$ and $3$ times the square root of their own piece length. For this asymptotic step take $N>0$. Write $P=\int_{3/5}^3 r(x)\,dx$, $Q=\int_{3/5}^3 g(x)\,dx$. Since the shortest piece length tends uniformly to infinity, (3)'s first-moment sum restricted to this window yields

$$
 \mathbb E Z_* \longrightarrow
 \mu=\frac{(PQ)^2}{4\pi}\int_w^{1-w}\frac{dx}{\sqrt{x(1-x)}}
 =\frac{(PQ)^2}{6}.
$$

The integral uses $w=\sin^2(\pi/12)$. Cauchy–Schwarz with $Z_*^2\le Z^2$ gives

$$
 \liminf (\log n)\Pr(Z_*>0)\ge 8\pi\mu^2.                     \tag{4}
$$

For any counted occurrence let $u=\sqrt{2a}$ and $v=\sqrt{2b}$. The four quantities $j,h,K-j,L-h$ lie in $[3u/5+1,3u+1]$ for the first two and $[3v/5+1,3v+1]$ for the other two. In the two rectangle bounds of Section 2 the ratios of earlier to later lengths occur in opposite orders. Hence uniformly on this event,

$$
 \min(p,1-p)\ \ge\
 \frac1{(1+5u/v)(1+5v/u)}-o(1)\ \ge\ 1/46-o(1),
$$

since $u/v+v/u\le4$. Also $\min(K,L)/\sqrt m\ge(3/5)\sqrt{3/2}-o(1)$ using $u+v\ge\sqrt{2N}\sqrt{3/2}$. Although $Z_*$ depends on the original cuts, each occurrence certifies these bounds on the matching alone. We can therefore apply (2) pointwise on $\{Z_*>0\}$ and discard its complement by nonnegativity. Combining with (4) gives

$$
 \liminf (\log n)a_n\ge
 8\pi\mu^2\frac35\sqrt{\frac32}\frac{45}{46^2}
 >1/300.
$$

For the last inequality $P>0.82,Q>0.91$ suffice. Run `python check.py` with assertions enabled for rational lower bounds by the degree-31 Taylor polynomial of $\exp(-y)$ at $y=x^2/2$ (positive remainder), using $3.14<\pi<22/7$. The same file tests the cut representation, both forced outcomes, (1) and (3) by literal graph enumeration for all pairs through $m=9$.

The logarithmic loss enters through the second moment of coincident exposed positions. The conditional variance criterion allows more general connecting paths, for which a scale-independent lower bound is still needed.

## Research record

[PC-91693](https://openrsi.foundation/openrsi-physics/commons/p/PC-091693/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). All pairs of walk strings through nine increments using the literal graph definition. Verified the matching cuts, forced rectangles, covariance identity, first two moments for odd coincidences and a rational lower bound for the limiting coefficient.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
