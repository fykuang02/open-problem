# A quantitative upper bound on the slow-bond current loss

**Partial result for [PC-90580](https://openrsi.foundation/openrsi-physics/commons/p/PC-090580/).** With natural logarithms and $A=\log(1/\varepsilon)$, I obtain
$$
 \boxed{\displaystyle
 \liminf_{\varepsilon\downarrow0}
 \frac{\log(1/\Delta(\varepsilon))\log A}{A^2}
 \ge\frac1{228}.}                                                 \tag{1}
$$
The same bound holds for $\Xi=\tau-4$. In particular for all sufficiently small $\varepsilon$ the loss is at most $\exp[-A^2/(229\log A)]$. The bound is stronger than every fixed power of $\varepsilon$ but weaker than the stretched exponential in milestone 2. No matching lower bound, exponent in inverse powers of $\varepsilon$, or value of the conjectural constant is established.

[Sarkar, Sly and Zhang (SSZ), pp. 2–3](https://arxiv.org/pdf/2109.04563#page=2) prove the infinite-order transition and explicitly anticipate an upper bound with a superlinear power of the logarithm. This proof uses their proxy path method and two of their estimates in the **homogeneous** model. To let the number of scales grow, I put all diagonal subintervals on a single good event, locate the costs at first and last diagonal contacts, and vary the ratio of consecutive scales with the remaining allowed path error. The ratios are integer cubes. No unspecified threshold from a fixed-order induction is used.

## 1. Geometric inputs and coupling

As in the question let $\mathbf a=(a,a)$, $a\in\mathbb Z$. Give every vertex an independent exponential weight of mean one and include both endpoints in each up-right path weight. Write $T$ for the ordinary maximum. To obtain the slow model multiply the weights at $\mathbf a$ by $(1-\varepsilon)^{-1}$. Thus every extra weight is nonnegative, and at most $2\varepsilon$ times the original for $\varepsilon<1/2$. Put
$$
 Z_{a,b}=T^\varepsilon_{\mathbf a,\mathbf b}-T_{\mathbf a,\mathbf b}
 \quad (a\le b).
$$
Singletons count, with $Z_{a,a}$ the extra weight at that point. Call an ordinary path $x$-near if its weight is within $x$ of the ordinary maximum for its own endpoints. All its subpaths are $x$-near by splicing.

Here are the precise SSZ estimates used. We translate along the diagonal freely.

1. Fix a cube $m$, $w=m^{2/3}$, and an integer $n$ with $n^{0.99}<m$. At the diagonal locations $\mathbf{im}$ in $[0,n]$ put open anti-diagonal barriers consisting of the sites $(im+y,im-y)$ with $|y|<hw$, $h\ge1$. If $x\le m^{1/3}$, [SSZ, Theorem 3.5, with the definition on p. 7](https://arxiv.org/pdf/2109.04563#page=9) bounds the probability that **some** $x$-near path between points of distinct such barriers hits more than
$$
 1+M h(\log w)^{32} (n/m)^{1/3}
$$
barriers by $C h^{3/2}e^{-cM}$, for $M>0$.
2. For large $m,d$ with $2m\le d$, [SSZ, Lemma 4.2](https://arxiv.org/pdf/2109.04563#page=20) bounds by $e^{-c(\log d)^3}$ the probability that some $m^{1/3}$-near path from $(y,-y)$ to $\mathbf d$, with $|y|\ge(\log d)^5 m^{2/3}$, hits the diagonal at $\mathbf b$ with $0\le b\le m$. Indeed an intersection forces the lemma's two-passage inequality, and geometry gives $|y|\le b$.

Both inputs have universal positive constants. Only their powers enter the asymptotic coefficient.

## 2. The scale schedule

Fix $0<\delta<1/4$. For $A$ sufficiently large set
$$
 k=\left\lfloor\frac{(1-2\delta)A}{76\log A}\right\rfloor,\quad
 m_0=\left\lceil e^{A^{3/4}/3}\right\rceil^3 .
$$
For $0\le j<k$ put
$$
 r_j=\min\left\{\frac{\log m_j}{100},(1-\delta)A-76j\log A\right\},
 \quad R_j=\lfloor e^{r_j/3}\rfloor^3,\quad m_{j+1}=m_j R_j .
$$
Every $R_j$ tends uniformly to infinity. Since $\log m_{j+1}\le1.01\log m_j$, $m_{j+1}^{0.99}<m_j$. Write $n_*=m_k$. Then
$$
 \log n_*=\left(\frac{1-2\delta}{152}+o(1)\right)\frac{A^2}{\log A}. \tag{2}
$$
Indeed the first argument of the minimum can bind for at most $O(\log A)$ initial steps. While it binds, $\log m_j$ grows by a factor at least $1.005$ for large $A$, and after it stops binding it stays larger than the decreasing second argument. The resulting error in summing the second arguments is $O(A\log A)$. The floor costs $o(1)$ per step since $r_j$ is uniformly large. The arithmetic sum gives (2). In particular $\log n_*\le A^2$ for large $A$.

Set
$$
 \eta_0=4\varepsilon A^2m_0^{2/3},\qquad
 \eta_{j+1}=4 A^{76}\eta_j .
$$
We have $\log\eta_j=-A+76j\log A+o(A)$ uniformly through $k$, so
$$
 R_j\eta_j\le e^{-\delta A/2}\quad(0\le j<k),\qquad \eta_k\le1 .   \tag{3}
$$

## 3. One good event for all scales

Work in a diagonal interval $[0,n_*]$. Require all its diagonal weights to be at most $A^2$. For every scale $j<k$, put $m=m_j$, $n=m_{j+1}$ and require the first SSZ bound on the actual number of hits with
$$
 x=m^{1/3},\qquad h=A^{10},\qquad M=A^2
$$
on every translated barrier grid starting at any integer $a\in[0,n_*]$. One may use the full iid field outside the interval. Also exclude the second SSZ event at scale $m$ with every translated starting center and every endpoint within the working interval, when their separation $d$ is at least $2m$.

The complement has probability at most $e^{-c'A^2}$ for some fixed $c'>0$ and sufficiently large $A$. There are at most $O(k(n_*+1)^2)$ requirements. Their log count is $o(A^2)$ by (2). The first SSZ failure bound is $CA^{15}e^{-c A^2}$, while in the second $\log d\ge\log m_0\ge A^{3/4}$, so its exponent has order at least $A^{9/4}$. The diagonal bound follows from the elementary exponential tail. This union is taken once, without a separate probability loss for each subproblem in an induction tree.

## 4. Diagonal interval induction

On the good event, for every $0\le a\le b\le n_*$ with $b-a\le m_j$,
$$
 Z_{a,b}\le \eta_j m_j^{1/3}.                                     \tag{4}
$$
For $j=0$ sum at most $m_0+1$ extra diagonal weights. For a step take $b-a\le n=R_j m$, $m=m_j$, and divide the diagonal indices starting at $a$ into blocks of width $m$. Use left-closed right-open blocks, including the final endpoint in the last block when necessary to keep at most $R_j$ blocks. Every block has diagonal span at most $m$.

Take a slow maximizing path. Within each block with diagonal contacts let $\mathbf u,\mathbf v$ be its first and last contacts. Replace the path between these contacts by an ordinary geodesic with those endpoints. This includes a singleton contact. Call the result $\gamma$. The modified segments have disjoint vertex sets. Each original segment was maximizing in the slow model and every reinforced vertex was included. Therefore
$$
 T^\varepsilon_{\mathbf a,\mathbf b}-T(\gamma)
 =\sum_{\text{contact blocks}} Z_{u,v}
 \le R_j\eta_j m^{1/3}\le m^{1/3}.
$$
Here $T(\gamma)$ denotes ordinary path weight. In particular $\gamma$ is $m^{1/3}$-near for its endpoints and still hits the diagonal in every contact block. Also $Z_{a,b}$ is bounded by the displayed sum.

Consider a contact block starting at $a+im$ with remaining distance $d=b-a-im\ge 2m$. The point of $\gamma$ on the starting anti-diagonal lies on its open barrier. Otherwise the subpath to $\mathbf b$ violates the second good-event requirement, since $h=A^{10}\ge(\log d)^5$. There are at most two remaining blocks of smaller $d$. The number of barriers hit is controlled even when $b-a$ is not a multiple of $m$. If two or more are hit, restrict $\gamma$ between its first and last hit on this grid. This is a near path with endpoints precisely as required by the first good-event estimate. A single hit already satisfies that bound.

Thus the number of contact blocks is at most
$$
 3+A^2 A^{10}(\log w)^{32} R_j^{1/3}
 \le 4 A^{76} R_j^{1/3}.
$$
Here $\log w\le A^2$. Multiplication by $\eta_j m^{1/3}$ proves (4) at $j+1$. This argument needs no estimate on reinforced paths between arbitrary off-diagonal endpoints.

## 5. Infinite length

Let $V_*$ be the maximum $Z_{a,b}$ within the working interval. It is always at most the sum of all its extra weights, of $L^2$ norm $O(\varepsilon(n_*+1))$. Consequently (4), (3) and Cauchy–Schwarz give
$$
 \mathbb E V_*\le n_*^{1/3}+O(\varepsilon(n_*+1)e^{-c'A^2/2}).
$$
For an arbitrarily long passage of diagonal span $D$, partition its diagonal into blocks of width $n_*$. Repeat the first-to-last-contact replacement in each block. The resulting ordinary path has weight at most the ordinary maximum. By linearity of expectation and translation invariance,
$$
 \mathbb E Z_{0,D}\le (D/n_*+1)\mathbb E V_* .
$$
Take $D\to\infty$ first. The time constants specified in the question yield
$$
 \Xi(\varepsilon)\le n_*^{-2/3}+O(\varepsilon e^{-c'A^2/2}).
$$
The error is negligible on the scale in (2). This gives the lower bound $(1-2\delta)/228$ for the normalized logarithm in (1) with $\Xi$ in place of $\Delta$. Let $\delta\downarrow0$ and use $\Delta=\Xi/[4(4+\Xi)]$. This proves (1).

## Reproduction

Run `python -I -B -X utf8 check.py` with standard Python. The [output](output.txt) includes 1,300 exact integer-weight tests of the disjoint replacement identity, including short final blocks and singleton contacts. The scale checks use logarithms and illustrate (2) with rounding of the cube ratios omitted. They do not estimate the small-$\varepsilon$ threshold for the probabilistic bounds.
