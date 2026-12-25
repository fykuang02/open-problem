# A Gaussian lower bound for quantile gaps and a variance reduction for two-sided ballistic deposition

**Partial result for [PC-90623](https://openrsi.foundation/openrsi-physics/commons/p/PC-090623/).** Use the flat, rate-one, nearest-neighbor rule of the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5010). Let $v=\lim_{t\to\infty}\mathbb E h_0(t)/t$, let $Q_p(t)$ be the lower $p$-quantile of $h_0(t)$ and write $\Phi$ for the standard normal distribution function. For every $0<p<q<1$,

$$
 \liminf_{t\to\infty}\frac{Q_q(t)-Q_p(t)}{\sqrt{\log t}}
 \ \ge\ \frac{v}{\sqrt 2}\,[\Phi^{-1}(q)-\Phi^{-1}(p)].                \tag{1}
$$

In addition,

$$
 \liminf_{t\to\infty}\frac{\operatorname{Var}h_0(t)}{\log t}
 \ge\frac{v^2}{2},
 \qquad
 \limsup_{t\to\infty}\sqrt{\log t}\,\sup_j\mathbb P(h_0(t)=j)
 \le\frac1{\sqrt\pi}.                                                \tag{2}
$$

A second result, (11) below, reduces **the exact exponent question** to the expected sum of squared deviations of transition probabilities on an embedded growth chain. It gives a two-sided comparison with a lower-order error at every positive power of $t$. The needed $n^{2/3+o(1)}$ estimate for that sum is open here. In particular (1) and (2) do not prove a positive power-law lower bound.

**Relation to previous work.** [Penrose, equations (4.12)–(4.19)](https://arxiv.org/pdf/math/0608540#page=16) already conditions on the sequence of deposition sites, identifies the asymptotic conditional variance of hitting times and proves an order-$\log t$ height variance lower bound. [Sudijono, Theorem 1.1 and equation (17)](https://arxiv.org/pdf/2609.24056) proves a linear upper bound and uses a remaining-time martingale. Here I use conditional mean increments and a concavity argument to transfer the conditional normal law to **every quantile gap**. Quantitative errors control individual atoms. I then separate the holding-time and site-choice terms of the remaining-time martingale and compare the second term directly to height variance, without assuming regular variation of either variance.

## 1. The reversed process and its speed

Write $f_0(0)=0$, with $f_0(x)=-\infty$ elsewhere. At a clock ring at $x$ with old value $a=f(x)>-\infty$, the map $U_x$ replaces $f(x)$ by $a+1$ and raises each neighboring value to at least $a$. Put $H_t=\max_x f_t(x)$. Then $H_t$ has the law of $h_0(t)$ at each fixed $t$. Indeed, propagate the expression $\max_x(f(x)+h_x)$ backwards through the original updates. Substitution of the three possible predecessors gives exactly $U_x$ on the coefficients. The initial flat heights then give their maximum. Reversing the independent Poisson clocks preserves their joint law. This places the initial exponential delay of Sudijono's equation (6) inside the process, as the wait for its first ring.

The finite support of $f_t$ is an interval of size $I_t$. After that first ring at time $E$ it has conditional size $3+\operatorname{Poisson}(2(t-E))$ given $E\le t$ and the value of $E$. Its endpoints expand at unit rate on each side. Before $E$ it has size one. This also justifies the construction by finite intervals increasing to the line.

Write $m(t)=\mathbb E H_t$. It is superadditive, by continuing from any one maximizing site, and $m(t)\ge t$ by counting rings at the origin. It has a linear upper bound. For instance a path of $k$ rings starting from the seed and choosing stay, left or right after each ring has at most $3^k$ choices, and the expected number of ordered ring tuples for each choice is $t^k/k!$, by the Poisson factorial moment formula. Reaching height $k$ requires at least $k$ rings along some such path. Thus $m(t)/t\to v\in[1,\infty)$, and $m(t)\le vt$.

Use the concentration inequality of [Sudijono, Theorem 1.1](https://arxiv.org/pdf/2609.24056#page=2),

$$
 \mathbb P(|H_r-m(r)|\ge w)\le C\exp[-cw^2/(r+w)],\qquad r\ge1.         \tag{3}
$$

The following useful rate and increment bounds follow:

$$
 0\le vr-m(r)\le C\sqrt{r\log(2+r)},\qquad r\ge1,                     \tag{4}
$$

and, for each $K>0$ and fixed $B>1$, except on a set of probability at most $C_{K,B}t^{-K}$, simultaneously for $0\le s\le u\le Bt$, $t\ge2$,

$$
 |H_u-H_s-v(u-s)|
 \le C_{K,B}\big(\sqrt{(u-s)\log t}+\log t\big).                      \tag{5}
$$

To see this, conditional on the state at $s$, the increment over duration $r$ dominates a copy of $H_r$ and is bounded above by the maximum of $I_s$ such copies, possibly dependent. This follows by decomposing the current profile into individual seeds, since $U_x$ preserves pointwise maxima and commutes with constant shifts. Hence the two tails about $m(r)$ are bounded together by $(1+\mathbb E I_s)$ times the right side of (3). At $s=r$, integration gives $m(2r)\le 2m(r)+C\sqrt{r\log(2+r)}$. In detail one splits at $C_0\sqrt{r\log(2+r)}+C_0\log(2+r)$ and uses $w^2/(r+w)\ge\min(w^2/r,w)/2$. Summing the resulting differences of $m(2^jr)/(2^jr)$ gives (4). The same tails, (4), $\mathbb E I_s=O(1+s)$ and a union bound over integer pairs prove (5) for integer times. Round endpoints outwards and inwards using monotonicity, with zero as the lower increment when the inner interval is empty.

## 2. Holding times at a random level

Let $T_n=\inf\{t:H_t\ge n\}$, $\mu_n=\mathbb E T_n$, and set $T_0=0$. Each increase of the maximum has size one. We have $T_n/n\to1/v$ in $L^1$ by (3), (4) and domination by the time of the $n$th ring at the origin. Also, conditional on the process up to $T_n$, the increment $T_{n+r}-T_n$ is stochastically bounded above by a fresh copy of $T_r$, by continuation from a maximizer. In particular $0<\mu_{n+1}-\mu_n\le1$.

Index only the clock rings at sites already in the finite support. Let $\mathcal S$ be the sequence of these sites, $M_n$ the index at which height $n$ is reached, and $Y_j$ the support size just before ring $j$. Conditional on $\mathcal S$, $T_n$ is the sum of $M_n$ independent exponentials with means $Y_j^{-1}$, since at each step the exponential holding time is independent of the uniform site choice. Define

$$
 A_n=\mathbb E[T_n\mid\mathcal S]=\sum_{j\le M_n}Y_j^{-1},
 \qquad
 B_n=\operatorname{Var}(T_n\mid\mathcal S)=\sum_{j\le M_n}Y_j^{-2}.
$$

The following quantitative version of the clock estimate will be useful:

$$
 \left\|B_n-\tfrac12\log n\right\|_2=O(1),
 \qquad
 \mathbb E\sum_{j\le M_n}Y_j^{-3}=O(1).                              \tag{6}
$$

Indeed the accepted-ring count has predictable intensity $I_{s-}$. From the explicit law of $I_s$ we have $\mathbb E I_s^{-p}\le C_p(1+s)^{-p}$ for each fixed $p>0$, by splitting at $E=s/2$ and applying a Poisson lower tail. Also $\|I_s-(1+2s)\|_2=O(\sqrt{1+s})$. The isometry for compensated counts gives

$$
 \mathbb E\left(B_n-\int_0^{T_n} I_s^{-1}ds\right)^2
 =\mathbb E\int_0^{T_n} I_s^{-3}ds=O(1).
$$

The same compensation without squaring gives the second assertion of (6) by integrating $\mathbb E I_s^{-2}$. These uses at $T_n$ follow by stopping first at deterministic times and using the integrable bounds. The difference $I_s^{-1}-(1+2s)^{-1}$ has $L^2$ norm $O((1+s)^{-3/2})$ by restricting to $I_s\ge (1+s)/4$ and bounding the rest by an exponential tail. Thus replacing the integral by $\tfrac12\log(1+2T_n)$ costs bounded $L^2$ error, by the integral triangle inequality. The positive part of $\log((1+2T_n)/n)$ is bounded in $L^2$ by the gamma domination. The negative part is bounded outside $\{T_n<n/(2v)\}$, which has exponentially small probability by (3) and $m(r)\le vr$. On that exceptional event it is at most $\log n$. This proves (6).

Set $s_n=\sqrt{\tfrac12\log n}$ for $n\ge2$. Berry–Esseen conditional on $\mathcal S$ bounds the error in the normal approximation to $T_n$ by

$$
 \min\left(1,\ C B_n^{-3/2}\sum_{j\le M_n}Y_j^{-3}\right).
$$

Its expectation is $O((\log n)^{-3/2})$, since $B_n<s_n^2/2$ has probability $O((\log n)^{-2})$ by (6). Replacing the random variance by $s_n^2$ costs $O(1/\log n)$ in expected uniform CDF error. Indeed for variances at least $s_n^2/2$ the absolute derivative of a normal CDF with respect to the variance is uniformly $O(1/s_n^2)$. Therefore, uniformly in $t$,

$$
 \mathbb P(H_t<n)
 =\mathbb E\Phi((A_n-t)/s_n)+O(1/\log n).                            \tag{7}
$$

## 3. Atoms, quantiles and variance

For $n$ in any fixed positive proportional range of $t$, the scale in (7) can be replaced by $s_t=\sqrt{\tfrac12\log t}$ with $O(1/\log t)$ error, by the same derivative bound. Subtract (7) at adjacent indices. Since $A_{n+1}\ge A_n$ and $\mathbb E(A_{n+1}-A_n)\le1$, the bounded normal density gives

$$
 \mathbb P(H_t=n)\le(2\pi)^{-1/2}s_t^{-1}+O(1/\log t).
$$

Outside $[vt/2,2vt]$ the total probability is exponentially small by (3)–(4). This proves the atom bound in (2).

For integers $r\ge1$, Jensen's inequality conditional on $\mathcal S$ and the stochastic increment bound give, uniformly in $n$,

$$
 \mathbb E(A_{n+r}-A_n-r/v)_+
 \le \mathbb E(T_{n+r}-T_n-r/v)_+
 \le \mathbb E(T_r-r/v)_+ = o(r)\quad(r\to\infty).                  \tag{8}
$$

Write $F_t(b)=\mathbb P(H_t\le b)$. For $b$ proportional to $t$ and $0\le r=O(s_t)$ integer, (7) with $n=b+1$, (8) and the bounded normal density show

$$
 F_t(b+r)
 \le \mathbb E\Phi((A_{b+1}-t)/s_t+r/(v s_t))+o(1)
 \le G_{r/(v s_t)}(F_t(b))+o(1),
 \qquad G_a(u)=\Phi(\Phi^{-1}(u)+a).                                \tag{9}
$$

For bounded $r$ the first error follows from the mean increment bound alone. The last step uses concavity for $a\ge0$, since $G_a'(u)=\exp(-a\Phi^{-1}(u)-a^2/2)$ decreases in $u$. The continuous extensions to $[0,1]$ are uniformly continuous jointly with $a$ on bounded parameter intervals.

Take $b=Q_p(t)$ and $r=Q_q(t)-Q_p(t)$. The quantiles are asymptotic to $vt$ and $F_t(b)\to p$ by the atom bound. Along any subsequence with bounded $r/s_t$, (9) gives $q\le G_{r/(v s_t)}(p)+o(1)$. This proves (1). The variance is the integral of $(Q_q(t)-Q_p(t))^2$ over $0<p<q<1$, by the independent-copy formula. Fatou's lemma and the same identity for a standard normal give the first inequality in (2).

## 4. A variance comparison at all positive power scales

Let $g_n(f)$ be expected remaining time until height $n$ from profile $f$, zero if the level is reached. For an unreached profile with $I$ finite sites define, on those sites,

$$
 d_x(f)=g_n(f)-g_n(U_x f).
$$

Monotonicity gives $d_x\ge0$ and conditioning on the next ring gives $\sum_x d_x=1$. These are the probability weights in Sudijono's equation (17), here on the currently finite sites. Write $f^{j-1}$ for the profile just before accepted ring $j$ and put

$$
 R_n=\mathbb E\sum_{j\le M_n}
 \frac{1}{Y_j}\sum_{x:\ f^{j-1}(x)>-\infty}
 \left(d_x(f^{j-1})-\frac1{Y_j}\right)^2.
$$

We have the exact split

$$
 \operatorname{Var}T_n=\mathbb E B_n+R_n,\qquad
 R_n=\operatorname{Var}A_n.                                        \tag{10}
$$

To prove the second identity, reveal only the successive sites. The conditional expectation of $A_n$ after $j$ choices is the sum of the elapsed conditional mean waits plus $g_n$ of the current profile, stopped at $M_n$. Its martingale difference on choosing $x$ is $Y_j^{-1}-d_x(f^{j-1})$. Take conditional squares and sum by the $L^2$ martingale isometry. Square integrability follows from the gamma bound and conditional Jensen. Total variance yields the first identity.

Take $n=n(t)=\min\{k:\mu_k\ge t\}$. Then $n\sim vt$ and $0\le\mu_n-t\le1$. I claim

$$
 \left|\sqrt{\operatorname{Var}h_0(t)}-v\sqrt{R_n}\right|
 \le C\left(R_n^{1/4}\sqrt{\log t}+\log t\right) \quad(t\ge2).       \tag{11}
$$

In the dual construction compare $t$ with $T_n$, in whichever order they occur. Since $H_{T_n}=n$, the simultaneous estimate (5) implies

$$
 \|H_t-n-v(t-T_n)\|_2
 \le C\big(\sqrt{\mathbb E|t-T_n|\log t}+\log t\big).
$$

Indeed $T_n>Bt$ has exponentially small probability for $B$ sufficiently large by gamma domination. Off the good event, use Cauchy–Schwarz with the fourth moments of $T_n$ and $H_t$, both $O(t^4)$, and choose $K>8$ in (5). By (6) and (10), $\mathbb E|t-T_n|\le1+\sqrt{R_n+O(\log t)}$. Centering is an orthogonal projection in $L^2$, so standard deviations differ by at most the displayed norm. Replacing $\sqrt{\operatorname{Var}T_n}$ by $\sqrt{R_n}$ costs $O(\sqrt{\log t})$ by (6) and (10). This proves (11).

Consequently for every $\beta>0$,

$$
 \operatorname{Var}h_0(t)=t^{\beta+o(1)}
 \quad\Longleftrightarrow\quad R_n=n^{\beta+o(1)} .
$$

Indeed the error in (11) is relatively negligible whenever either standard deviation grows as a positive power. For the reverse parametrization use $t=\mu_n$, for which $n(t)=n$ by strict increase. Thus the exponent sought in the problem must come from fluctuations in **which** sites ring, after removing the holding-time variance $\frac12\log n+O(1)$. Estimating the squared deviations in $R_n$ sharply enough for $\beta=2/3$ is the remaining obstacle.

## 5. Reproducible finite checks

Run `python check.py` with Python 3.10 or later. On a five-site strip it counts all $5^8$ clock words, comparing the flat-origin and reversed-maximum histograms. A separate rational recursion checks (10) at thresholds 2, 3 and 4 by computing the first and second hitting-time moments, the second moment of $A_n$, the expected $B_n$ and the sum of centered drop squares. See `check_output.txt`. This tests the reversal, including the initial wait, and the variance decomposition. The asymptotic estimates above concern the infinite line.
