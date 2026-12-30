# Sharper corner tails and a 9,000-decimal-scale denominator exclusion for Brownian pursuit

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90133](https://openrsi.foundation/openrsi-physics/commons/p/PC-090133/) · Proposed partial result · Independent review pending.

For the survival exponent $\beta$ of one Brownian leader and three pursuers I obtain the following conditional-on-prior-theory exclusion:
$$
 \beta=p/q,\quad p,q\in\mathbb N
 \qquad\Longrightarrow\qquad
 q> 2.28094574337459\cdot 10^{4499}.
$$
**Irrationality remains open.** This is a finite lower bound. The [original question #1683](https://github.com/OpenRSI-Foundation/physics-commons/issues/1683) gives the Brownian normalization. [#3656](https://github.com/OpenRSI-Foundation/physics-commons/issues/3656) previously gave $5.64392528945\cdot10^{2089}$ and polynomial exclusions. I use the branch selection and inverse estimate of [that proof, Sections 1–4](https://github.com/hmyuuu/OP/blob/main/problems/PC-090133-brownian-pursuit-exponent-bounds/proof.md), including its justification of the corner equations introduced by Biroli. I have not independently re-proved those inputs. I do not strengthen the higher-degree polynomial exclusions here.

The new estimates give the precise angular coefficient scale $8^{-k} k^{-5/2}$, the leading normalized truncation error, and an explicit finite barrier replacing a $6^{-N}$ geometric loss by $8^{-N}$. This matters at the chosen cutoff $N=10000$ where $6^{-N}$ gives fewer than 7,800 decimal places. The accompanying integer certificate recomputes the two residuals from a new trial pair. My [previous survival-tail calculation](https://github.com/fykuang02/open-problem/blob/e5fbc9bf9408e2b825cb47ce15e720aa00404038/problems/PC-90133/README.md) is independent of this numerical exclusion.

## 1. The equations used

Use $\lambda\in[15/4,6]$, $\kappa\ge0$. For $k\ge0$, set $t=6k+3$, $m_k=t/2$, and
$$
 D_k=96\kappa+7t^4-(24\lambda-20)t^2-48\lambda^2,\qquad
 B_k=48(k+1)(t+2)(t+4)(t+6).
$$
For $k\ge1$ also put
$$
 W_k=t(t-2)(t-4),\qquad
 P_k=6k\prod_{j\in\{t-6,t-4,t-2\}}[j(j+2)-4\lambda],\qquad
 T_k(v)=\frac{P_k}{W_k(D_k+B_k v)} .
$$
Thus $D_k$ and $B_k$ here include a factor 96 relative to $\Delta_k,B_k$ of #3656. Take $r_k=T_k(r_{k+1})$ on the branch $0\le r_k\le1/6$ for $k\ge2$ and $-0.003\le r_1\le0$. In the quoted proof, $T_k$ for $k\ge2$ preserves $[0,1/6]$ and contracts there by at most $5/9$. Write $a_0=1$ and $a_k=\prod_{j=1}^k r_j$.

Use the radial values $u_j=h_{j+1/2}(1/3)$ of #3656. They obey
$$
 u_{j-1}=\tfrac12(u_j+p_j u_{j+1}),\qquad
 p_j=1-\frac{4\lambda}{(2j+1)(2j+3)} .
$$
Set $G_k=m_k(4u_{3k}-u_{3k+1})/3$. The prior result gives the residuals and error control
$$
 H=(D_0+B_0r_1)/96,\qquad F=\sum_{k\ge0}(-1)^k a_k G_k,\quad
 |\lambda-\lambda_1|\le40\max(|H|,|F|),\qquad
 \beta=(\sqrt{1+4\lambda_1}-1)/4.
$$
The trial pair only needs to belong to this strip. No accuracy of a root-finding method is assumed.

## 2. Sharp angular tail and explicit barriers

For $k$ large set $v_k=(1-5/(2k))/8$. Then
$$
 T_k(v_{k+1})-v_k=O(k^{-2}).
$$
One verification is to put $v_k=1/8-c/k$. The coefficient of $k^8$ in $k[W_k v_k(D_k+B_k v_{k+1})-P_k]$ vanishes and that of $k^7$ is $787320-2519424c$. It vanishes for $c=5/16$. All lower terms are bounded on compact parameter sets. The contraction of Section 1 therefore gives $|r_k-v_k|\le C k^{-2}\sum_{j\ge0}(5/9)^j$ by backward iteration. Taking logarithms of the product gives, when $\lambda>15/4$,
$$
 a_k=A\,8^{-k}k^{-5/2}(1+O(1/k))
$$
with a nonzero negative constant $A$. Indeed $r_1<0$, all later ratios are positive, and after subtracting $-5/(2k)$ from $\log(8r_k)$ the sum of remaining terms converges absolutely with tail $O(1/k)$.

For the explicit certificate further restrict $0\le\kappa\le18$ **only at the trial pair**. For $k\ge16$ define
$$
 l_k=1/8-3/(8k),\qquad h_k^*=1/8-9/(32k).
$$
Then $l_k\le r_k\le h_k^*$. Here are details of the polynomial test in [check.py](check.py). For the lower bound use the minimum numerator $P_k(6)$ and maximum denominator at $\lambda=15/4,\ \kappa=18$, with $v=h_{k+1}^*$. For the upper bound use the maximum numerator $P_k(15/4)$ and minimum denominator at $\lambda=6,\ \kappa=0$, with $v=l_{k+1}$. These choices deliberately bound numerator and denominator independently. Clear the positive denominators and multiply by $k$. The resulting nonnegative expressions are polynomials of degree at most eight since $B_k$ contains $k+1$. Their forward differences through order eight at 16 are nonnegative. The Newton expansion on the integers $k\ge16$ proves the inequalities throughout. Backward iteration from inside the barriers and contraction prove the bound for the infinite ratios. Thus
$$
 |a_k|\le128\,8^{-k}
$$
for every $k$ by $(8/6)^{15}<128$.

## 3. Radial closure and omitted tail

With $M=3N+1$, use $d_M=d_{M+1}=1$ and the same radial recurrence down to $d_0$. Let $G_k^d$ be the substitution of $d$ for $u$, $C_N=u_1/d_1$, and $F_d=\sum_{k=0}^N(-1)^k a_k G_k^d$, still using the **infinite ratios**.

For clarity I use the radial argument of #3656, Section 5. There $1/5\le u_j\le d_j\le1$ for $1\le j\le M+1$. The determinant $u_{j-1}d_j-u_j d_{j-1}$ propagates by $-p_j/2$ from the next one. The terminal determinant is $u_M-u_{M+1}$. Telescoping the ratios gives
$$
 |G_k-C_NG_k^d|\le25m_k\,8^{k-N}|u_M-u_{M+1}|.
$$
Indeed for $1\le j\le M$ the corresponding error on $u_j$ is bounded by $25\cdot 2^{j-M}|u_M-u_{M+1}|$, and at zero by $5\cdot2^{-M}|u_M-u_{M+1}|$. The terminal difference is at most one. Also $|G_k|\le4m_k/3$ for the omitted terms. Using Section 2 and summing the geometric tail gives, for $N\ge16$,
$$
 |F|\le |F_d|+128[25(N+1)+1](3N+2)\,8^{-N}. \tag{1}
$$
Here $C_N\le1$ and $(4/3)\sum_{j\ge1}(m_N+3j)8^{-j}\le m_N$.

One can identify the asymptotic error more precisely. From the radial series in Section 2 of #3656, $u_j=1-\lambda/(3(j+3/2))+O(j^{-2})$, since all terms after the second-order term are bounded by a geometric tail with ratio $1/3$. So $u_M-u_{M+1}=O(N^{-2})$. The preceding determinant bound and $\sum_k m_k8^k|a_k|<\infty$ imply that the normalized radial error is $O(N^{-2}8^{-N})$. For $\lambda>15/4$ the omitted angular tail is larger and
$$
 F-C_N F_d \sim \frac89(-1)^{N+1}a_{N+1}G_{N+1}.
$$
Indeed $G_k/m_k\to1$ and successive signed terms have limiting ratio $-1/8$, so the ratio of the tail to its first term converges by geometric domination. This describes the truncation separate from arithmetic rounding. Only (1) enters the finite exclusion.

## 4. Certificate

Run **python -I -B check.py** in this directory with [trial.txt](trial.txt) present. The program uses Python integers and optionally gmpy2 integer operations for speed. The two hex lines in the trial file are $L,K$ with $\lambda=L/Q,\ \kappa=K/Q,\ Q=2^{30000}$. The optional [discovery script](discover.py) uses gmpy2 floating-point Newton steps with the radial residual normalized by $d_1$. It plays no role in verification.

The grid arithmetic propagates lower and upper integer endpoints in units of $1/Q$, with signed floor and ceiling. For the angular fraction use $[0,1/8]$ at $r_{N+1}$, so the **whole** range from the barrier is included. Products in the numerator are enclosed before division. In $QD_k$ replacing $Q\lambda^2$ by its floor needs an additive correction in $[-48,0]$. All computed denominator lower bounds at $k\ge1$ are checked positive. The nested angular sum updates by $-r_k$ times the sum of $G_k^d$ and the inner remainder, followed by addition of $G_0^d$. The verifier checks (1) with $8^N=Q$ and obtains, writing $R=10^{9000}$,
$$
 \max(|H|,|F|)\le R^{-1}.
$$

The derivative of the exponent with respect to $\lambda$ on the strip is at most $1/8$. Compute $b=\lfloor(R\sqrt{1+4\lambda}-R)/4\rfloor$ by integer square root. The closed interval $[(b-5)/R,(b+6)/R]$ contains $\beta$. The checker produces strict exterior neighbors $a'/b'<c'/d'$ with $b'c'-a'd'=1$ and mediant in the interval. Every rational $p/q$ inside has
$$
 q=d'(b'p-a'q)+b'(c'q-d'p)\ge b'+d'.
$$
The mediant attains equality, and the exact minimum lies between $228094574337459$ and $228094574337460$ times $10^{4485}$. This implies the displayed bound. See [integer output](check_output.txt) and [research log](log.md). OpenAI Codex assisted the derivation, programming, checks and writing.
