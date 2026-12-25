# The very far tail at every time

Part of [the PC-8266 analysis](solution.md). Write $\tau=|Jt|>0$ and label up spins by particles. A configuration differs from the sharp wall by finitely many exchanges. If its particle positions in descending order are $x_1>x_2>\cdots$, let $\lambda_i=x_i+i-1$. This is a partition. Its area $N=|\lambda|$ is the number of inversions (hole before particle). The count to the right of the origin is
$$
 Q=\#\{i:x_i\ge1\}=\max\{i:\lambda_i\ge i\},
$$
where the maximum of the empty set is zero. Thus $Q\ge m$ means that the diagram contains the square $\square_m$ of side $m$. A finite chain with $L$ sites on either side corresponds to a box of height and width $L$. Take the infinite-chain limit at each time as explained below.

**Result.** When the positive integer $m$ tends to infinity and $\tau/m\to0$, with no exceptional times,
$$
 \log\Pr_\tau(Q\ge m)
 =-2m^2\log(m/\tau)+(3-6\log2)m^2+o(m^2).
 \tag{T1}
$$
In particular even the second term here is independent of the interaction. The proof works uniformly for bounded real XXZ anisotropy $\Delta$ with the same transverse coupling, including the requested $\Delta=1$. This is a large-count limit. It is separate from the fixed-ray large-deviation regime and from fluctuations about the mean.

## 1. Paths and shortest amplitudes

Up to the sign of time and a scalar, the generator is
$$
 H_\Delta=-\tfrac12(U+D)+\tfrac{\Delta}{2}\deg,
$$
where $U,D$ add and remove one box with unit matrix element and $\deg$ counts unequal nearest-neighbor pairs. The graph degree is at most $1+2\sqrt{2N}$ since $d$ distinct positive row lengths require at least $d(d+1)/2$ boxes. At a finite boundary one uses only allowed moves. All amplitudes below use $e^{-izH_\Delta}$ starting at the empty diagram $0$.

On the unrestricted diagrams $DU-UD=I$. Off the diagonal, adding and removing distinct boxes can be done in either order when both moves as a pair are allowed: the common predecessor and successor are the intersection and union of the two distinct diagrams at that level. On the diagonal the number of addable corners exceeds the removable ones by one. Denote the number of increasing paths to $\lambda$ by $f^\lambda$. For $n=|\lambda|$ we have
$$
 \langle\lambda|e^{s(U+D)}|0\rangle
 =e^{s^2/2}s^n f^\lambda/n!,\qquad
 \sum_{|\lambda|=n}(f^\lambda)^2=n!.
 \tag{T2}
$$
The first is a formal power series identity, obtained by differentiating $e^{s^2/2}e^{sU}|0\rangle$ and using $D|0\rangle=0$. The second follows from $\langle0|D^nU^n|0\rangle=n!$. All coefficients are nonnegative.

For the square put
$$
 H_m=\prod_{i=0}^{m-1}\frac{(m+i)!}{i!},\qquad
 b_m(\tau)=\frac{(\tau/2)^{m^2}}{H_m}.
$$
Then $f^{\square_m}/(m^2)!=1/H_m$. To verify this, represent the $m$ rows by strictly ordered coordinates $\lambda_i+m-i$. Each step increases a single coordinate. Antisymmetrizing the unrestricted path count over permutations of the starting positions cancels all paths with collisions by interchanging the two histories before the first collision. Only the ordered start can reach the ordered end without collision. This gives $\det[1/(m-i+j)!]_{i,j=1}^m$ after division by $(m^2)!$. Multiply row $i$ by $(2m-i)!$ to get descending factorials of degrees $m-j$ in $2m-i$. The determinant is the Vandermonde product $\prod_{i=0}^{m-1}i!$ with positive sign. This proves the formula. The same count holds for the shortest paths in a finite box containing the square.

Expand the evolution by the number of off-diagonal moves, keeping the diagonal exactly. With $n+2l$ moves the ordered integration volume is $|z|^{n+2l}/(n+2l)!$ along the straight segment. By (T2) the absolute value of this contribution is at most
$$
 \frac{(|z|/2)^n f^\lambda}{n!}\,\frac{(|z|^2/8)^l}{l!}
 \exp\!\left\{|\operatorname{Im}z|\,|\Delta|
 [1/2+\sqrt{2(n+2l)}]\right\}.
 \tag{T3}
$$
This bound also holds at finite size by deleting invalid paths. It is locally summable, and each path of fixed length eventually sees no boundary. In particular the limiting amplitudes are entire. For real time the squared majorants sum over all diagrams to at most $\exp(\tau^2/2)$ by (T2). This proves fixed-time convergence of the entire probability law, including polynomial moments by the factorial in (T2). The total mass is one.

## 2. Upper bound

For $Q\ge m$ split the diagram into the square, the extension to its right in the top $m$ rows (partition $\xi$), and all rows below it (partition $\zeta$). Increasing paths restrict to increasing paths on each part. Dropping the ordering constraints between parts and counting the interlacings gives
$$
 \frac{f^\lambda}{|\lambda|!}
 \le H_m^{-1}\frac{f^\xi}{|\xi|!}\frac{f^\zeta}{|\zeta|!}.
$$
Summing (T3) over $l$ at real time, squaring and summing independently over the two partitions by (T2), we obtain
$$
 \Pr_\tau(Q\ge m)\le b_m(\tau)^2 e^{3\tau^2/4}.
 \tag{T4}
$$
At this stage there is no restriction on the ratio $\tau/m$.

## 3. Lower bound without excluding zeros of an individual amplitude

Let $F_M(z)=\langle\square_M|e^{-izH_\Delta}|0\rangle$ and $g_M(z)=F_M(z)H_M/(iz/2)^{M^2}$. The singularity is removable and $g_M(0)=1$. By (T3), uniformly on $|z|\le R$,
$$
 |g_M(z)|\le\exp[C(MR+R^2)]\qquad(M\ge1).
 \tag{T5}
$$
Indeed bound the term proportional to $R\sqrt l$ in the exponent by $l+C R^2$ and sum the resulting exponential series. All constants in this section can be chosen for a fixed bound on $|\Delta|$.

If $m\tau$ is smaller than a sufficiently small fixed constant $b>0$, (T5) on $|z|=1/m$ and the Taylor series at zero give $|g_m(\tau)-1|\le1/2$. This directly gives a lower bound $b_m(\tau)^2/4$. In the remaining case put
$$
 k=\left\lceil A\sqrt{m\tau}\right\rceil,\qquad M=m+k,\qquad K=k^2,
$$
with $A$ a sufficiently large fixed constant. When $\tau/m$ is small enough, $k\le m$ and $K=O(m\tau)$ since $m\tau\ge b$. Expand $g_M$ at $z=\tau$ and evaluate at zero. By (T5) on the circle of radius $2\tau$ about $\tau$, the absolute Taylor tail after order $K$ is bounded by
$$
 2^{-K}\exp[C(3M\tau+9\tau^2)]\le1/2.
$$
Such a choice is possible by first fixing $b$, then $A$, then the upper bound on $\tau/m$.

Every diagram reachable from $\square_M$ by at most $K$ moves still contains $\square_m$. Losing box $(m,m)$ requires at least $(k+1)^2$ deletions. Moreover along these paths the degree is $O(M+k)$. By the row and column bound at each step, for $0\le l\le K$,
$$
 |F_M^{(l)}(\tau)|\le
 [C'(M+k)]^l\,\Pr_\tau(Q\ge m)^{1/2}.
 \tag{T6}
$$
One can first use this on finite boxes of side at least $M$ and then pass to the limit by compact convergence. The factor on the right comes from the support of $H_\Delta^l|\square_M\rangle$ and Cauchy–Schwarz.

Apply the product rule for $z^{-M^2}F_M(z)$ to the retained Taylor polynomial. Taking absolute values and summing, using $\sum_{a=0}^K\binom{M^2+a-1}{a}=\binom{M^2+K}{K}$, gives
$$
 \frac12\le
 \frac{\Pr_\tau(Q\ge m)^{1/2}}{b_M(\tau)}
 \binom{M^2+K}{K}\exp[C'(M+k)\tau].
 \tag{T7}
$$
This argument controls the whole event even if an individual real-time amplitude cancels. The logarithmic cost from the binomial and exponential is $O(m\tau\log(2+m/\tau))=o(m^2)$. Also
$$
 H_{j+1}/H_j=(2j)!(2j+1)!/(j!)^2 .
$$
Stirling's formula thus gives $|\log b_M-\log b_m|=O(km[1+\log(m/\tau)])=o(m^2)$. The small-$m\tau$ case needed no change of square. From (T4) and (T7),
$$
 \log\Pr_\tau(Q\ge m)=2\log b_m(\tau)+o(m^2).
$$
Finally $\log H_m=m^2\log m+(2\log 2-3/2)m^2+O(m\log(2m))$ by summing Stirling's formula. Equivalently the constant is $\int_0^1\int_0^1\log(x+y)\,dx\,dy$. This proves (T1).
