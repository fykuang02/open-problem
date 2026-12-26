# PC-90948 · A factor four from alternating intervals in polymer stacks

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090948/) · [Original discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/8471)

For the 3D IPDSAW of [den Hollander and Pétrélis](https://arxiv.org/pdf/2612.32509) I obtain
$$
 \liminf_{\alpha\to\infty}e^\alpha\beta_c(\alpha)\ \ge\ 4.
$$
For every $0<c<4$ the right derivative of the excess free energy in $\beta$ is bounded above by a strictly negative constant throughout $0\le\beta\le c e^{-\alpha}$ for all sufficiently large $\alpha$. This does **not** control the left derivative at criticality.

[Zhang and Cui, #9012](https://github.com/OpenRSI-Foundation/physics-commons/issues/9012) give the scale and the lower coefficient $184/159$. I use their [stack representation and entropy argument](https://github.com/DelicateNorman/pc-90948/blob/2a0cb1b33a6a5575ff022f2781868608c0e88e38/submission/proof.md). The gain here comes from changing many heights at the price of two sites. A high density of alternating columns makes those collective moves abundant while the intraplane deficit per column approaches one.

## Trial stacks

Write $s=e^{-\alpha}$, $q=\sqrt{s}$. A plane with $N$ columns is encoded by binary heights $h_0=h_N=0$, $h_1,\ldots,h_{N-1}\in\{0,1\}$. The successive differences give the stretches. Its length $t$ lies in $[N,2N]$. Its deficit $b=t-H$ is
$$
 N+\tfrac12\left(|h_1|+|h_{N-1}|+\sum_{i=1}^{N-1}|h_{i+1}-h_{i-1}|\right).
$$
Write $d(x,y)$ for the sum over columns of the cardinalities of the symmetric differences of the height sets $\{h_{i-1},h_i\}$. Use auxiliary words $y_j$ and reverse the order of heights in every even plane to obtain the physical stack. This is an injection. Since both ends are zero, simultaneous reversal just permutes columns. Direct substitution of the contact counts into the weight divided by $\exp((\alpha+\beta)L)$ gives
$$
 s^{r-1} q^{t_1+t_r}\exp(-\beta\sum_{j=1}^r b_j)
 q^{\sum_{j=1}^{r-1}d(y_j,y_{j+1})}.
$$

Let $N=km+1$ with $m\ge3$. In each plane the $k$ successive blocks of $m$ interior heights have independent common law $\pi$. Within a block start with a fair bit and switch at each bond with probability $p\in(0,1)$ independently. The expected deficit satisfies
$$
 \mathbb E b\le k B_m+2,\qquad B_m=m+2+(m-2)p(1-p).
$$
Indeed, each of $k(m-2)$ internal triples contributes $p(1-p)$ in expectation. The remaining $2k$ differences cost at most $1/2$ each, and the endpoints cost at most one together.

## Plane-to-plane dynamics

Inside a block flip all bits of any contiguous interval of length $j$ avoiding the first and last bits, provided the interval is alternating. Length one is allowed. These moves give distinct neighbours and are reversible as a graph. All internal columns are unchanged as sets. Each of the two outside columns changes by **one** site, regardless of the adjacent bit. Thus simultaneous moves in different blocks cost exactly a factor $s$ per moving block.

On this finite graph let
$$
 a(x,y)=\sqrt{\pi(y)/\pi(x)},\quad r_x=\sum_{y\sim x}a(x,y),\qquad M_m=\max_x r_x.
$$
For $s M_m<1$ take transition probabilities $s a(x,y)$ to neighbours and $1-s r_x$ to stay. Run these chains independently along the stack starting in their reversible law $\pi$. The entropy of a transition plus its mean log interplane move weight is at least
$$
 -\sum_x\pi(x)(1-s r_x)\log(1-s r_x)
 \ \ge\ s(1-s M_m)W_m,\qquad W_m=\sum_x\pi(x)r_x.
$$
In fact the first expression is exact, as the directed log ratios cancel by reversibility.

The independent switch representation gives a closed formula. For one interval the internal $j-1$ switches must all be present. Each of the two independent outside switch bits is toggled, giving mean square-root ratio $2\sqrt{p(1-p)}$ per bit. Thus
$$
 W_m=4p(1-p)\sum_{j=1}^{m-2}(m-1-j)p^{j-1}.
$$
For fixed $p$, $W_m/m\to4p$. A single-bit move alone would only give $4p(1-p)$ per site in this limit.

## Passage to pressure and slope

Set $r=N$ and let $k$ tend to infinity with $p,m,\alpha,\beta$ fixed. Jensen's inequality for the sum of normalized weights divided by their trial probabilities gives a log lower bound
$$
 kr[s(1-sM_m)W_m-\beta B_m]-O_{m,p,\alpha,\beta}(N).
$$
Here the initial entropy is nonnegative, endpoint lengths and the factor $s^{r-1}$ cost only $O(N)$, and losing one row of transitions costs $O(k)$. Total lengths range between $N^2$ and $2N^2$. Taking the largest length-class sum loses at most $\log(2N^2)$ in the log lower bound. Using the existence and nonnegativity of the limiting excess pressure $F$ from the question gives
$$
 F(\alpha,\beta)\ge
 \frac{[s(1-sM_m)W_m-\beta B_m]_+}{2m}.
$$
First send $\alpha$ to infinity with a fixed finite trial graph. Then send $m$ to infinity, and lastly $p$ to one. The lower coefficient for $\beta_c$ tends to $4p/(1+p(1-p))$ and then to four. No uniform bound on $M_m$ is needed. For example $p=99/100$, $m=10000$ already give $W_m/B_m>3.8$ using the first two terms of the geometric sum $(1-p)\sum_{j=1}^{m-2}(m-1-j)p^{j-1}=m-2-p/(1-p)+p^{m-1}/(1-p)$.

Given $c<4$ positive, fix $p,m$ with $W_m/B_m>c$. On the stated interval we have $F\ge a_c s$ with $a_c>0$ for small enough $s$. Using the upper bound in [#9012](https://github.com/OpenRSI-Foundation/physics-commons/issues/9012) gives $\beta_c\le 2^{26}s$ eventually. By convexity the right derivative is at most $-F/(\beta_c-\beta)\le-a_c2^{-26}$. Only this last slope corollary uses the earlier upper estimate. The argument does not imply that the trial stacks are typical.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
