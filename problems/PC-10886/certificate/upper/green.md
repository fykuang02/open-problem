# Independent Green integral certificates

Run `python -B green.py` in this directory. Only the Python standard library is needed. The code verifies both ends of the five intervals in [Qiu, Table 4 and Certificate 6.6](https://arxiv.org/html/2611.31872v1#S6) directly by integration. The input consists of the five test polynomials, their normalizations and the claimed endpoints. No closed form for the cubic lattice Green function is assumed.

Let $k_i$ be independent uniform angles on $[-\pi,\pi]$, $X_i=\cos k_i$, and $S=X_1+X_2+X_3$. The integral for a test polynomial $P$ is $J=\mathbb E[P(X)/(6-2S)]$. After expanding the products in Table 4, group monomials by their sorted exponents $m=(m_1,m_2,m_3)$. This implements the permutation average because the measure and denominator are symmetric. The code verifies the sum of the absolute grouped coefficients against each stated norm. It encloses each monomial integral

$$
G_m=\int_0^\infty e^{-6t}\,\mathbb E[X^m e^{2tS}]\,dt
$$

and combines the resulting rational intervals with the appropriate coefficient signs. Interchanging the integrals is justified by $|X^m|\le 1$ and integrability of the reciprocal denominator, whose only singularity is of order $|k|^{-2}$ in dimension three.

## Short times

Use $T=81$, $N=900$. Put $B_{m,n}=\mathbb E[(2X)^m(2S)^n]$ and $c_{m,n}=B_{m,n}/(2^{|m|}6^n)$. The moments $B$ are integers, since they are constant Laurent coefficients after writing $2X_i=z_i+z_i^{-1}$. They are nonnegative by the same observation, and $c_{m,n}\le1$ by the absolute value bound.

Here are the recursions used by `short_time`. For binary exponents with $j$ ones, denote $B_{m,n}$ by $A_{j,n}$. For one angle write $H_p(t)=\mathbb E[(2X_1)^p e^{2t X_1}]$. Integrating the derivative of $\sin k_1\,(2\cos k_1)^{p-1} e^{2t\cos k_1}$ over a full period yields, for $p\ge1$,

$$
H_{p+1}=4H_{p-1}+\frac{4(p-1)H_{p-2}-pH_p}{t},
$$

where the term multiplied by $p-1$ vanishes at $p=1$. In particular $H'_0=H_1$ and $H'_1=4H_0-H_1/t$. Differentiating $H_0^{3-j}H_1^j$ and comparing coefficients of $t^{n-1}/(n-1)!$ gives

$$
(n+j)A_{j,n}=n[(3-j)A_{j+1,n-1}+4j A_{j-1,n-1}]\quad(n\ge1),
\qquad A_{j,0}=\mathbf1_{j=0}.
$$

Terms with zero coefficient are omitted. For the remaining exponents, multiply the first recurrence by $H_a H_b$ and compare Taylor coefficients to obtain

$$
 B_{(a,b,p+1),n}=4 B_{(a,b,p-1),n}
 +\frac{4(p-1)B_{(a,b,p-2),n+1}-p B_{(a,b,p),n+1}}{n+1}.
$$

Each substitution lowers total degree, initially at most four. All divisions here are checked for zero remainder.

With $Y$ a Poisson variable of mean $x=6T$, the integral up to $T$ is exactly

$$
 \frac16\sum_{n\ge0} c_{m,n}\Pr(Y>n)
 =\mathbb E\left[\frac16\sum_{n=0}^{Y-1}c_{m,n}\right].
$$

Indeed, integrate the exponential series termwise and apply integration by parts to the resulting integer gamma integrals. This is a deterministic sum identity. No samples are drawn. The sum inside the expectation is increasing in $Y$ and at most $Y/6$. Conditioning on $Y\le N$ gives a lower bound, with absolute loss at most $\mathbb E[Y\mathbf1_{Y>N}]/6=T\Pr(Y\ge N)$. Put $P_n=N!\sum_{j=0}^n x^j/j!$. The conditional survival probability for $0\le n<N$ is $(P_N-P_n)/P_N$. For the omitted terms the geometric ratio after index $N+1$ is at most $x/(N+2)<1$. Hence the loss is at most

$$
\frac{T}{P_N}\left(x^N+\frac{x^{N+1}(N+2)}{(N+1)(N+2-x)}\right)<10^{-50}.
$$

## Long times

For each exponent $0\le p\le4$ set

$$
L_p(t)=\sqrt{4\pi t}\,\mathbb E[X_1^p e^{-2t(1-X_1)}]
=\frac{\sqrt{4\pi t}}{\pi}
\int_0^1\frac{(1-2u)^p e^{-4tu}}{\sqrt{u(1-u)}}\,du .
$$

The substitution is $u=\sin^2(k_1/2)$. Write $b_j=\binom{2j}{j}/4^j$ and $d_j=(1/2)_j=\prod_{i=0}^{j-1}(i+1/2)$. Replace $(1-u)^{-1/2}$ by $\sum_{j=0}^{R-1}b_j u^j$ with $R=27$ and integrate the resulting polynomial times $u^{-1/2} e^{-4tu}$ up to infinity. The half-integer gamma integral gives the approximation

$$
A_p(T/t)=\sum_{j=0}^{R-1}\sum_{i=0}^p
   b_j\binom pi(-2)^i \frac{d_{i+j}}{(4T)^{i+j}}\left(\frac Tt\right)^{i+j}.
$$

For every $t\ge T$, the following three estimates bound the normalized error.

1. On $0\le u\le1/2$ the omitted binomial series is at most $2u^R$, since $b_j\le1$. The resulting error is at most $2d_R/(4T)^R$.
2. The original contribution on $1/2\le u\le1$ is bounded by $\sqrt{4\pi t}\,e^{-2t}\le4\sqrt T e^{-T}$, using the normalized arcsine measure and monotonicity.
3. For the polynomial integral over $u\ge1/2$, use $|1-2u|^p\le(2u)^p$ and $e^{-4tu}\le e^{-T}e^{-2tu}$. Extending this majorant to zero bounds the contribution by $\sqrt2\,2^p e^{-T}\sum_{j<R} b_j d_{p+j}/(2T)^{p+j}\le32R e^{-T}$, since $p+j<2T$.

As $e>8/3$, the uniform error is at most
$$
 \epsilon=\frac{2d_R}{(4T)^R}+(4\sqrt T+32R)(3/8)^T.
$$
The sum of absolute coefficients of each $A_p$ is checked to be less than two. Thus both $A_p(T/t)$ and $L_p(t)$ have absolute value less than three. Telescoping a product of three factors gives error at most $27\epsilon$.

Write $\prod_{i=1}^3 A_{m_i}(v)=\sum_j a_j v^j$. The long-time contribution lies in the interval

$$
 \frac{1}{4\pi^{3/2}\sqrt T}\left[
 \sum_j\frac{a_j}{2j+1}-27\epsilon,\ 
 \sum_j\frac{a_j}{2j+1}+27\epsilon\right].
$$

This follows by integrating $(4\pi t)^{-3/2}(T/t)^j$ termwise. The rational bounds for $\pi$ use the identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, verified by the tangent addition formula with both sides divided by four in $(0,\pi/2)$. Each arctangent is bracketed by 40 and 41 terms of its alternating series. Integer square roots enclose $\sqrt\pi$ on a mesh of $10^{-46}$.

## Verification

No rounding is needed for the moment sums or polynomial integration. The final intervals have width below $10^{-29}$. For every row the checker verifies strict inclusion between $(j_i-1)/10^{18}$ and $j_i/10^{18}$ where $j_i$ is the corresponding integer in Table 4. A reproducible diagnostic is the common floor of $10^{25}$ times both computed endpoints.

| Row | $\lfloor 10^{25}J_i\rfloor$ |
|---:|---:|
| 29 | 809691925523207260477025 |
| 32 | 68603776291243116903128 |
| 33 | 66730888213068268216317 |
| 35 | 240274971601694803814602 |
| 69 | 839851414510468467901589 |
