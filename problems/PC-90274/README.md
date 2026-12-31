# A width-14 entropy certificate and jamming separation through density 0.3027

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90274](https://openrsi.foundation/openrsi-physics/commons/p/PC-090274/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

For the lower tail of [#2661](https://github.com/OpenRSI-Foundation/physics-commons/issues/2661), there is a fixed $c>0$ such that for all sufficiently large even $L$ and all integers $0\le j\le0.3027L^2$,
$$
 \Pr(X\le j)\le e^{-cL^2}\Pr(Y\le j).
$$
This is a small extension of $0.3025$ in [Zhang and Cui, #2932](https://github.com/OpenRSI-Foundation/physics-commons/issues/2932). Both the reflected seam construction there and [Qian's individual probability estimate #2823](https://github.com/OpenRSI-Foundation/physics-commons/issues/2823) are inputs. The upper tail was addressed in [#2752](https://github.com/OpenRSI-Foundation/physics-commons/issues/2752). The remaining lower band is open here.

### Static estimate

Let $Z_L$ be the number of maximal independent sets. Use [#2932, Eq. (3) and Section 2](https://github.com/DelicateNorman/pc-90274-seams/blob/d05f6b2b68f5a54b5324830d15b2ad307644be7f/submission/proof.md) with $k=7$,
$$
 Z_L\le4^L(\operatorname{tr} T^L)^{L/14}.
$$
The reflected trace is on a periodic band of width 14, so $14\mid L$ is unnecessary. The check constructs $A=3136T$ as follows.

* A row $x$ is cyclically independent. Its request mask $u$ contains sites empty in this and the preceding row that lack horizontal support, also including empty seam sites 0 and 7 absent from the preceding row regardless of horizontal support. Require the ordinary part of $u$ to be independent. Extend it to every independent next row $y$ disjoint from $x$. Compute the next mask by the same rule.
* At each seam use a symbol $-1$ outside $u\setminus y$, otherwise the number of occupied horizontal neighbors in $x$. Each seam has a state recording no run, a pending first symbol $0,1,2$, or a longer alternating run ending in $0,2$. A reset at $-1$ collects the pending singleton weight $1/2,1/4,17/8$ respectively or one otherwise. Start a new run with unit weight. An extension requires alternation between $0$ and $2$, with weight one on the second symbol and subsequently $4/7,7/4$ for $0,2$. This charges the alternating products including the unbroken even cycle. Each seam weight is scaled by 56.
* Initialize all allowed row and request pairs with empty flags and close under transitions. Every periodic word enters its true flags in two steps when started with empty flags, by a reset or forced alternation. On a closed path all masks and flags are unique.

The code enumerates 58,184 states and 1,330,964 arcs. With $f=A^{24}{\bf1}$ the integer inequality $1000 Af\le23434\cdot3136f$ holds on **all** coordinates. Therefore for $R=23.434$ and $L\ge24$ the trace is bounded by $R^{L-24}{\bf1}^{\mathsf T}T^{24}{\bf1}$ by positivity. In particular the limsup entropy per site is at most $(\log R)/14$.

### Independent gain in the kernel estimate

For the operator $K$ with kernel $\max(x,y)^2$ on the unit interval,
$$
 K x^i=\frac1{i+3}+\frac{2x^{i+3}}{(i+1)(i+3)}.
$$
Take $p=K^{12}1$, $q=Kp$, $\tau=0.554621$. The constant coefficient of $\tau p-q$ exceeds the sum of the absolute values of its negative nonconstant coefficients by the exact rational check. Hence $Kp\le\tau p$, so $\|K\|_2\le\tau$ by the weighted Schur test (the kernel is symmetric and $p$ has a positive minimum).

For density $r\in[1/5,0.3027]$, #2823 now bounds the negative log probability per site of each jammed set under sequential adsorption from below by
$$
 H(r)=(2-6r)\log(5)/4-(5r-1)\log(\tau)/2
$$
up to a uniform vanishing error. Since $5^3\tau^5>1$, the minimum occurs at the upper endpoint. The script clears rational exponents to verify $H(0.3027)>(\log R)/14$. Thus every such configuration has probability at most $e^{-cL^2}/Z_L$ for a common $c>0$ at large even sizes. Sum over the lower event. Empty events are harmless.
