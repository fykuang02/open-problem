# A joint return-window bound for the critical almost Mathieu spectrum

Feng-Yuan Kuang (Huazhong University of Science and Technology)
[PC-090057](https://openrsi.foundation/openrsi-physics/commons/p/PC-090057/) · OpenAI Codex assisted with research, proofs, writing and checks.

## Partial result

Using the window estimates of [#3619](https://github.com/OpenRSI-Foundation/physics-commons/issues/3619), I obtain
$$
 \dim_{\rm H}(\Sigma_\alpha\cap I)\ \ge\ \frac{140}{1327}>0.1055
$$
for almost every irrational frequency and **all** open intervals meeting the spectrum. The exceptional frequencies have Hausdorff dimension strictly below one. The earlier explicit bound was $133/1323$. The [upper bound of Becker, Jitomirskaya and Krasovsky](https://arxiv.org/abs/1909.04429) remains $1/2$. Almost-sure constancy remains open.

The improvement comes from optimizing two terms at the same growth rate and proving concavity in a fluctuating norm bound. A second gain uses five transfer steps before estimating the tail. This note depends on the written [proof of #3619, §§1–4.1](https://github.com/hmyuuu/OP/blob/main/problems/PC-090057-critical-aubry-andre-hausdorff-bounds/proof.md), including its spectral estimates and continued-fraction deviation lemma. Its later semiclassical inputs are unnecessary.

## Imported estimates

Write $q_k$ for the regular convergent denominators, $x_k=G^k\alpha$ with $Gx=\{1/x\}$, $a_i=\lfloor1/x_{i-1}\rfloor$, $\delta_k=|q_k\alpha-p_k|$. Use $F(n)=\sum_{j<n}u_j(E)^2$ for the signed-sine half-line orthogonal polynomials in §1 there. Put $P_k=\log F(q_k+q_{k-5})$, $d_k=P_k-P_{k-1}\ge0$, $b_k=P_{k-1}-P_{k-6}$. Immediately before (12) that proof gives, for every sufficiently large $k$, uniformly in real $E$,
$$
 c e^{-b_k}\le M_k z_k^2+R_k z_k,\quad
 c=165/169,\quad z_k=\sqrt{e^{d_k}-1},\quad R_k=2.11x_k,
$$
$$
 M_k=1+4\pi\left(2\delta_k+
 \sum_{i=1}^{k-5} f(x_{i-1})\prod_{j=i}^k x_j\right),\qquad
 f(x)=1+\lfloor\log_2\lfloor1/x\rfloor\rfloor .
$$
For $z_k\ge1$ this follows trivially. By (6)–(7) there, a uniform lower bound $\log F(q_n)\ge \lambda n-O_\alpha(1)$ and eventual $\log q_n\le Ln$ give local spectral dimension at least $\lambda/(\lambda+L)$. Indeed those estimates give a power bound of any smaller exponent on an endpoint probability measure with full spectral support.

## Joint maximization

Set $U(m,r)=\max_{z\ge0}(mz^2+rz)/(1+z^2)^{11/2}$, with $m>0,r\ge0$. Its unique positive maximizing argument solves
$$
 9mz^3+10rz^2-2mz-r=0.
$$
After division by $z$ the polynomial is strictly increasing on the positive axis and the root lies between $1/\sqrt{10}$ and $\sqrt{2/9}$. The derivative of $\log U$ in $m$ equals $(m+r/z)^{-1}$. It decreases because
$$
 z_m=\frac{2-9z^2}{18mz+10r+r/z^2},
 \qquad r z_m/z^2 < 1
$$
by $10z^2\ge1$. This proves the required concavity even though $U$ itself is a maximum of linear functions. Hence
$$
 b_k+\tfrac{11}{2}d_k\ge\log c-\log U(M_k,R_k).
$$
Summing costs at most $(21/2)P_n$ on the left as each increment occurs in at most five later $b_k$.

## Averaging with the Gauss transfer operator

Write $d\nu=dx/((1+x)\log2)$, $w(x)=(1+0.15x)/(1+x)$, and
$$
 \mathcal P h(x)=\sum_{a\ge1}\frac{(1+x)h(1/(a+x))}{(a+x)(a+x+1)},\qquad
 Th=\mathcal P(x h).
$$
The estimate $Tw\le0.405w$ is (14) of the cited proof. The accompanying integer certificate gives $T^5\mathcal P f\le0.032306 w$. Thus
$$
 4\pi\sum_{j\ge5} T^j\mathcal P f \le 0.71 w.
$$
For any fixed nonnegative continuous $V$ on the closed unit interval, the time mean of $V(x_k)(M_k-1)$ is consequently at most $\int 0.71V(x)xw(x)\,d\nu$ in limsup, almost surely. Averaging lag $j=k-i$ gives $\int V(x)x\, T^j\mathcal P f(x)\,d\nu$ before the factor $4\pi$, by change of variables on inverse branches and ergodicity. Tails are controlled uniformly in the average by $\|V\|_\infty$ times the mean of $f$ times the sum of $1/\mathrm{Fib}_{j+2}$ over discarded lags, since the product of $j+1$ consecutive tails is bounded by this reciprocal by continued-fraction recurrence. The $\delta_k$ term vanishes.

Take $m(x)=1+0.71xw(x)$ and $V(x)=\partial_m\log U(m(x),2.11x)$. Applying the tangent upper bound to $\log U$ and averaging cancels the linear correction in the upper estimate. We obtain
$$
 \liminf_{n\to\infty}\frac{21 P_n}{2n}\ge
 \int\log\frac{c}{U(m(x),2.11x)}\,d\nu(x)>1.470 .
$$
All lower bounds before taking limits are independent of $E$. Therefore $\log F(q_n)\ge P_{n-1}\ge0.140n-O_\alpha(1)$. The Gauss mean $\pi^2/(12\log 2)<1.187$ for $-\log x$ gives the stated fraction.

For the exceptional-set assertion use the deviation lemma of §4.1 in #3619. It gives dimension strictly below one for infinitely many deviations by any fixed positive tolerance for each continuous test on the irrational interval of growth $O(1+\log a_1)$. First bound the average of $f$ by its mean plus one. Then discard a fixed tail whose weighted Fibonacci sum times this bound is smaller than a quarter of the strict integral slack, including the factor $4\pi\|V\|_\infty$. Apply the lemma to the finitely many remaining lag observables, continuous baseline and tangent terms, and $-\log x$, with tolerances summing after weighting to less than the remaining slack in their respective bounds. Each fixed lag observable is bounded by a constant times $f$ at its starting point. A finite union preserves the strict dimension deficit.

## Certificate details

On each of 4096 cells start with the upper endpoint in $\mathcal P f=1+\sum_{j\ge1}(1+x)/(2^j+x)$, bounding the omitted tail geometrically. For $T$ use the upper numerator and lower denominator, taking the larger input bound at the two extreme inverse cells. The inverse branches contract so at most two are needed. The tail after 100 uses $\sum_{a>100}a^{-3}\le1/(2\cdot100^2)$. Compare with $w$ at the right endpoint.

The integral uses right endpoints since both optimizer coefficients increase and the logarithm is positive. Bisect the maximizing cubic, using the upper root enclosure in the numerator of $U$ and the lower in its denominator. For $y=c^2/U^2>1$ sum 120 positive terms of $2\operatorname{atanh}((y-1)/(y+1))$ with downward rounding, then divide by $2\log 2$ using an upper bound. All comparisons are rational.

## Verification

Run `python -B check.py` with Python 3 and assertions enabled. [Recorded output](check_output.txt) · [Research log](log.md).
