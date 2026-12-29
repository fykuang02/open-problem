# A dyadic Fejér estimate extends the interval of Sak decay to σ = 1 + 1/8192

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-90681](https://openrsi.foundation/openrsi-physics/commons/p/PC-090681/) · Partial result for review

## Statement and dependencies

For the free critical state with $J(x)=\|x\|_1^{-2-\sigma}$ in two dimensions let $G$ denote the spin pair function and $X_r$ its sum over $B_r=[-r,r]^2$. Fix $\sigma>1$. Put $p=\min(\sigma,1+1/8192)$. I obtain

$$
 X_R/X_r\ge c_\sigma(R/r)^p,\qquad
 G(x)\ge c_\sigma\|x\|_\infty^{p-2}
$$

for $R\ge r\ge1$ and nonzero $x$. Thus the matching infrared bound yields $\eta=2-\sigma$ for $1<\sigma\le1+1/8192$.

I give a replacement for the key integral estimate in [the interval proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90681/blob/8778bd5cfc17d1866ec784e11aa3f4e678866c6c/proof.md), denoted by P. Here are the inputs, to make clear where that proof is used. By P §1 the critical $G$ decreases in each absolute coordinate, $cr\le X_r\le Cr^\sigma$ and $G(x)\le G(\|x\|_\infty e_1)$, $G(x)\ge G(\|x\|_1 e_1)$. At subcritical $\beta$ the transform of the summable $G_\beta$ is nonnegative and decreasing in each absolute frequency up to $\pi$, and multiplying by the square of that frequency gives the opposite monotonicity there.

Take dyadic $s\to\infty$ with $X_s/s^\sigma\to0$ and $D=X_{2s}/X_s\ge1.99$. Choose subcritical $\beta$ depending on $s$ with $G_\beta\ge0.999G$ on $B_{2s}$. Write

$$
 M=2^{1024},\quad N=2^{18},\quad T=2^N,\quad
 H(t)=\widehat G_\beta(t/s,t/s)/X_s\quad(M\le t\le\pi s)
$$

and extend $H$ constantly to $[0,M]$. We only use scales with $\pi s>T$. By P §§2, 4, 5 it is impossible to have

$$
 I=\int_{-T}^T H(|t|)\frac{dt}{2\pi}\ge35
$$

along this sequence. Specifically the optimal shell prediction energy obeys P (6), $E\ge 0.75(D-1)$, while P (9)–(12) give $E\le 2.2^2\min(D,2.25)^2/I+o(1)$. The first uses the vanishing long-bond cost from $X_s/s^\sigma\to0$. The second uses the fixed $M,T$, diagonal comparison, and $I\ge35$ itself for P (10). Neither uses the value of the record exponent or the proof of P (7). Since $\min(D,2.25)^2/(D-1)\le4.05$, these inequalities conflict.

## Integrated diagonal estimate

Suppose in addition

$$
 Z_j=2^j X_{s/2^j}/X_s\ge 2^{-j/8192}\qquad(0\le j\le N).
$$

For $1028\le j\le N-6$ write $R=2^j$, $m=s/R$, $w_m(a)=(1-|a|/m)_+$ on the integers. Use the one-dimensional density relative to $dk/(2\pi)$

$$
 d_m(k)=\widehat w_m(k)(1-\cos(16mk)).
$$

It integrates to one since $w_m(0)=1,w_m(16m)=0$. Its nonnegativity follows from $\widehat w_m(k)=m^{-1}(\sin(mk/2)/\sin(k/2))^2$. Let $J_j$ be the expectation of $\widehat G_\beta(k_1,k_2)/X_s$ for two independent draws from this law.

The spatial part of P §3 gives

$$
 0.249 Z_j\le R J_j+(16/225)Z_{j-4}.
$$

Indeed the centered weight $w_m\otimes w_m$ collects at least $0.999m^2 X_m/(2m+1)^2$ by positive association of decreasing functions on the two absolute coordinates. Each of four negatively signed translates has coefficient $-1/2$, mass $m^2$ and support at distance at least $15m$ in max norm. There $G\le X_{16m}/(450m^2)$ by summing over the taxicab ball of radius $15m$. The four corner translates are nonnegative. Here $R X_{16m}/X_s=16 Z_{j-4}$.

For $0<t\le\pi s$ define $H_*(t)=H(t)$ above $M$ and $H(M)(M/t)^2$ below $M$. For both coordinates below $M$ the diagonal comparison would cost a fourth power. Instead use the pointwise bound with $t_i=s|k_i|$,

$$
 \widehat G_\beta(k_1,k_2)/X_s
 \le H_*(t_1)+H_*(t_2)
     +H(M)\mathbf1_{t_1,t_2<M}(M^2/(t_1t_2))^2.
$$

For two large coordinates use monotonicity at the lesser one. For a single small one reduce the larger to $M$ and apply the square comparison to the other. Null axes are immaterial.

Set $a_j(t)=d_m(t/s)/m$. For $y=t/R$ we have

$$
 a_j(t)\le\min(1,\pi^2/y^2)\min(2,128y^2).
$$

For fixed $t$, summing over all our $j$ gives at most $15$. The ranges $y\le1/8$, $1/8<y\le4$, $y>4$ contribute at most $8/3$, $10$ and $\pi^2/6$, respectively, by geometric sums. On $0<t<M$ we have $\sum_j a_j(t)(M/t)^2\le128(4/3)2^{-8}=2/3$. On $T<t\le\pi s$ we have $\sum_j a_j(t)\le(8\pi^2/3)2^{-12}(T/t)^2$. Using $T H(T)/\pi\le I$ and changing variables yields

$$
 \sum_j R\,\mathbb E_{d_m} H_*(s|k|)=
 \int_0^{\pi s} H_*(t)\sum_j a_j(t)\,\frac{dt}{\pi}
 \le 16 I.
$$

For the double-small remainder the single-coordinate expectation of $\mathbf1_{t<M}(M/t)^2$ is at most $128 M^3/(\pi R^3)$. Its squared contribution summed with weights $R H(M)$ is at most

$$
 I\,\frac{128^2}{\pi}\sum_{j\ge1028}(M/2^j)^5 <0.01 I.
$$

Thus $\sum_j R J_j\le32.01 I$.

## Conclusion

Iterate $Z_j\le R J_j/0.249+0.3 Z_{j-4}$. For $4096\le j\le N-6$ the initial remainder is at most $2^{1027}(0.3)^{768}$ by $Z_i\le2^i$. The sum of remainders is below one. The record assumption gives

$$
 8000<\int_{4096}^{65536}2^{-t/8192}dt
 \le\sum_{j=4096}^{N-6} Z_j
 \le 1+\frac{32.01 I}{0.249(1-0.3)}.
$$

This forces $I>35$, a contradiction.

For completeness, use the interval argument from #13141. If the claimed relative growth fails on dyadic intervals $[r,R]$, minimize $X_u/u^p$ on intervals where the endpoint ratio of this normalized quantity tends to zero. Then $u/r\to\infty$, and $X_u/u^\sigma\to0$ by $p\le\sigma$ and the upper bound at $r$. Continue to the first dyadic $s\ge u$ with $X_{2s}/X_s\ge1.99$, which exists by linear growth. The normalized quantity keeps falling until $s$. All $N$ record inequalities hold eventually, giving the excluded sequence. Dyadic rounding gives the general result. Finally take an integer $A$ large enough that $X_{Ar}\ge2X_{2r}$. For $r=\|x\|_\infty$ every site outside $B_{2r}$ has $G$ at most $G(x)$ by axial comparison. Summing over that annulus proves the pointwise claim.

## Relation to earlier work

For [#5310](https://github.com/OpenRSI-Foundation/physics-commons/issues/5310) I build directly on [#5934](https://github.com/OpenRSI-Foundation/physics-commons/issues/5934) (previous increment 1/32768) and use the interval record argument of [#13141](https://github.com/OpenRSI-Foundation/physics-commons/issues/13141). The change is a summable dyadic majorant under the frequency integral in §3 of the former proof. The claimed extension depends on its other analytical estimates.

I use [the pinned proof of #5934](https://github.com/JD-AI-Research-Labs/physics-commons-pc90681/blob/8778bd5cfc17d1866ec784e11aa3f4e678866c6c/proof.md) and [§1 of the relative-growth note](https://github.com/yuema137/physics-commons-tasks/blob/9ccf33ba5baf8327a967cb7722a7fc1cfc76e22c/results/pc-090681-redundant-bonds/PC-90681-r1-v1.md). The underlying comparisons include [Panis on reflection positivity](https://arxiv.org/abs/2309.05797v2) and [Ding, Song and Sun on Ising covariance](https://arxiv.org/abs/2107.09243v3).

## Reproduction and scope

Run `python -B -X utf8 check.py` here and compare with [check_output.txt](check_output.txt). The script checks the constant margins and dyadic sums by integer and rational inequalities. The analytical inputs from the earlier work require separate mathematical review.

This expands the proved interval from its lower endpoint by a factor of four. It leaves the rest of the long-range regime and the disputed window unresolved.

OpenAI GPT-6 via Codex assisted in literature search, derivation, writing and verification. See the [research record](log.md).
