# An upper bound below two fifths for the first uniform bullet

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91344](https://openrsi.foundation/openrsi-physics/commons/p/PC-091344/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the analysis, comparison, writing and verification. Partial result for independent review.

## Result and prior work

For i.i.d. uniform speeds and unit firing intervals, with $\theta(v)$ the survival probability at initial speed $v$,
$$
 \int_0^1\theta(v)\,dv\le \frac{39660970}{100000000}<\frac25 .
$$
This leaves open whether the integral is positive. We use the shear from [#13101](https://github.com/OpenRSI-Foundation/physics-commons/issues/13101) and build on the $0.419298616095$ bound of [#14793](https://github.com/OpenRSI-Foundation/physics-commons/issues/14793), particularly [§§1,3–4 of its proof](https://github.com/gitchw/physics-commons-contributions/blob/791ce35b67b4f33c4ffb4f8a7c77fd470bf2eab3/pc91344/proof.md). We allow pair clearances depending on their distance from a protected line, extend the final piece of each prefix, and account for successive chances of a collision with the leader. [Meisel's potential-survivor criterion](https://arxiv.org/abs/2501.14219) concerns the sign question. No truncation of infinite-time survival is used here.

## Clear pairs

Use distance $X$ and level $y=\mathrm{time}-X$. Lines have the form $i+rX$ with independent slopes of CDF $F(r)=r/(1+r)$ for $r\ge0$, zero below zero. On each line the order of intersections is preserved, and no later emission can affect a collision strictly below its starting level.

A pair of consecutive slopes $r,s$ clears before the next level if $r>2s$. Put $h=\Pr(r>2s)$. For a protected slope $x$ starting $j$ levels before that pair, the pair clears without the protected trajectory touching its front exactly when also $x-r<j(r-s)$, by comparing at distance $1/(r-s)$. Denote the combined probability by
$$
 R_j(x)=\int F\left(\min\left\{r/2,\frac{(j+1)r-x}{j}\right\}\right)dF(r),
 \qquad W_k(x)=\prod_{i=1}^k R_{2i-1}(x),\quad W_0=1.
$$
Successive clear pairs cannot disturb each other because every disappearance precedes the next starting level. The conditions in $W_k$ suffice to protect the given line from them all. All ties may be discarded.

## A language of prefixes

Call a block starting at levels $1,\ldots,n$ clear if all its lines disappear below level $n+1$. We use only clear blocks having no shorter nonempty clear prefix. Include the pair above. For $n=2k+2$, $1\le k\le8$, include two types.

* In type I the first two slopes $p,x$ satisfy
$$
 \frac{n}{n-1}x<p<\frac{n-2}{n-3}x.
$$
The remaining $k$ pairs satisfy the tests of $W_k(x)$. The first two meet at level $2+x/(p-x)$ strictly between $n-1$ and $n+1$.
* In type II the first slope is $x$ and the last is $s<x/n$. The intervening pairs satisfy $W_k(x)$. The outer two meet at level $n+(n-1)s/(x-s)<n+1$. The inner pairs all clear below $n$.

Odd prefixes cannot clear by parity. A shorter even clear prefix would also clear in the full sample, impossible by the first particle's removal level in type I or partner in type II. The two types have distinct first partners. Thus their initial events are disjoint and the total selected mass is
$$
 c=h+\sum_{k=1}^8\int W_k(x)\left[
 F\left(\frac{n-2}{n-3}x\right)-F\left(\frac n{n-1}x\right)+F(x/n)\right]dF(x),
 \quad n=2k+2.
$$
In particular $c<1$, since the first 18 slopes can be strictly increasing.

Append a fixed last bullet of speed $v$, slope $a=1/v-1$. Let $B(v)$ sum over all prefix lengths (including zero) the probabilities that this last bullet survives alone. Before it we may concatenate any number of the selected clear blocks. There may additionally be one terminal piece in which the first particle disappears at or above its next release level but below the fixed last trajectory at that distance.

For length two its slopes $p,x$ satisfy $\max(x,2x-a)<p\le2x$. For $n=2k+2$, $1\le k\le4$, retain the same $W_k$ tests but change the two types to
$$
 \text{I}\quad\max\left(x,\frac{nx-a}{n-1}\right)<p\le\frac{nx}{n-1} ,
 \qquad
 \text{II}\quad x/n\le s<\min\left(x,\frac{x+(n-1)a}{n}\right).
$$
Indeed at the meeting distances $1/(p-x)$ and $(n-1)/(x-s)$ respectively, compare the above meeting levels with $n+1+aX$. Strict ordering at both ends ensures ordering until that meeting. Other pairs clear below $n+1$. These pieces have no clear prefix, including themselves, so the first-clear parsing is unique. Different possible terminal lengths after the parsing cannot coincide for a fixed total length. Let $D(a)$ be the sum of the terminal probabilities, integrating each displayed interval's CDF difference against $W_k(x)dF(x)$ (use $k=0$ for length two). Independence and nonnegative summation give
$$
 B(v)\ge b(v)=\frac{1+D(a)}{1-c}.
$$

## Loss and survival

In a fresh infinite tail let $P(v)$ be the probability of no actual survivor faster than $v$. Survivors in label order have decreasing speeds. For a proposed first surviving label the prefix must clear against its line and the subsequent tail must spare it. These are independent given its speed. The two systems fit together because the surviving line separates them. Summing the disjoint first-label events gives
$$
 P(v)\le 1-\int_v^1 b(w)\theta(w)\,dw .
$$
This uses only a lower bound on each prefix probability. A surviving extra leader leaves the tail unchanged and requires this no-faster-survivor event.

In the unchanged tail, inspect up to four successive pairs. If the first $i$ satisfy the tests of $W_i(a)$ and the next pair clears but fails the protected-line test, the leader cannot survive. Otherwise its unchanged trajectory would intersect that pair before its removal. The clear pairs leave the rest of the tail independent, so the joint probability with the no-faster-survivor event equals $P(v) W_i(a)(h-R_{2i+1}(a))$. These events are disjoint for different first failures. Hence
$$
 \theta(v)\le g(a)P(v),\qquad
 g(a)=1-\sum_{i=0}^3 W_i(a)(h-R_{2i+1}(a)).
$$
The loss increases with $a$ by coupling the same pairs (failure may move earlier), and $D(a)$ increases by inclusion.

## Integer certificate

The accompanying Python and NumPy check uses $N=2048$ bins and scale $M=10^8$. The grid for any slope $x$ is uniform in $F(x)$, so index $i$ represents $i/(N-i)$. Integer division rounds nonnegative quantities down. Details for auditing the enclosure follow.

* For $h$ and $R_j$ take left grid sums over $r$, rounding CDF values down and then the average down. The integrands increase from zero to at most one. Each exact value is within $1/N+2/M$ above its lower estimate. Thus the code uses the lower $h$, lower products $W_i$, and upper $R_j$ (adding $\lceil M/N\rceil+2$ units) in the loss. Each subtracted loss is rounded down.
* For $c$ and $D$ discard the final $x$ bin. On every other bin take the upper interval endpoint at the left $x$, and the lower interval endpoint at the right $x$, since both increase. Subtract an extra unit for rounding the subtrahend, and clip lower bounds at zero. Use $W_k$ at the right $x$ since it decreases. Multiplications and averages round down. This gives $c\ge0.49250839$. All scaled array intermediates are bounded by $\max(128MN^2,10M^2)$, below the signed 64-bit limit.
* Put $y_i=\int_{i/N}^{(i+1)/N}\theta(1-t)\,dt$. At each left $t=1-v$ the code computes an upper $g_i$ for $g$ and lower $b_i$ for $b$, valid across the bin by monotonicity. Then
$$
 0\le y_i\le (g_i/N)\left(1-\sum_{l<i}b_l y_l\right).
$$
With unit remaining capacity, a suffix bound $q$ updates backwards to $q+(g_i/N)(1-b_i q)_+$, by maximizing $u+q(1-b_i u)$ for $0\le u\le g_i/N$. Capacity stays nonnegative because $b_i<5$. Start with zero, round the product $b_i q$ down inside the positive part and the increment up. The final integer numerator $39660970$ gives the claimed bound.
