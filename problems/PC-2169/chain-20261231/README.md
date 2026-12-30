# PC-2169 · Logarithmic density of fast spreading in the hyperbolic Inozemtsev chain

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002169/) · [earlier note #5069](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5069/)

**Partial result for each fixed $\kappa>0$.** Let $R(t)$ be the root of the time average of the signed spin second moment in [the earlier manuscript, §§2 and 4](../manuscript.md), and put $\beta=(3-\sqrt3)/2$. The earlier lower power $3/5$ holds at all sufficiently large times and the exponent $\beta$ was obtained for a limsup. Here we show both
$$
 \liminf_{T\to\infty}\frac1{\log T}
 \int_1^T{\bf1}_{R(t)\ge c_\kappa t^\beta}\,\frac{dt}{t}\ \ge\ \frac1{3-\beta}=0.42264\ldots ,
 \qquad
 \inf_{T\ge2}\frac1{\log T}\int_1^T
 \log\left(\frac{R(t)}{t^\beta}\right)\frac{dt}{t}>-\infty .
$$
In particular fast spreading at this exponent cannot be confined to an arbitrarily sparse subsequence in logarithmic time. This does not imply a pointwise lower bound at exponent $\beta$.

### Argument

Use the earlier two-end bound (Y1) and spectral comparison (Y14). For the current spectral measure $\mu_\kappa$ set
$$
 U(t)^2=\int\frac{t^2}{1+t^2\omega^2}\,d\mu_\kappa(\omega).
$$
This is comparable to $R(t)^2$, and for all $t\ge1$ and sufficiently large $r$ we have
$t\le C U(t)(\sqrt r+t U(r)/r^{3/2})$.
Multiplying $U$ by a positive constant only changes $C$, so normalize it to make $U(t)\le t$. Put $f(x)=\log U(e^x)$ and $g(x)=f(x)-\beta x$. Positivity and the explicit spectral multiplier give $0\le f'\le1$ by differentiation. Now set $y(x)=2x-f(x)$. Then $y\ge x$, $1\le y'\le2$. At $r=e^x,t=e^{y(x)}$ the two terms are equal. Since $(1-\beta)(2-\beta)=1/2$, this gives
$$
 g(y(x))\ge -(1-\beta)g(x)-C_1
$$
for all $x\ge x_0$ with $C_1\ge0$ fixed. Simply replacing an exponent upper bound into (Y1) would not retain this relation between individual scales.

If $g(y)<-C_1$ and $y\ge y(x_0)$ then $g(x)>0$ at its unique preimage. Since $y(x)\ge x$, the length of this bad set in $[0,X]$ is bounded by
$$
 O(1)+\int_{x_0}^X{\bf1}_{g>0}(2-\beta-g')\,dx
 \le O(1)+(2-\beta)|\{x\in[0,X]:g(x)>0\}|.
$$
Here the derivative term contributes $g_+(x_0)-g_+(X)$. The set $g>0$ lies in the complement of the bad set. This proves the density assertion after comparison with $R$.

Likewise, writing $g_+,g_-$ for the positive and negative parts, the same substitution yields
$$
 \int_0^X g_-(y)dy
 \le O(1)+C_1 X+(2-\beta)(1-\beta)\int_0^X g_+(x)dx.
$$
The derivative term now integrates to a boundary difference of $g_+^2/2$, bounded above. Since $(2-\beta)(1-\beta)=1/2$, subtracting gives the asserted geometric-mean bound, even with a positive multiple of the integrated excess left over. All comparisons are uniform in time but can depend on $\kappa$. This is a consequence of the earlier microscopic inequality, with no claim of new control at $\kappa=0$ or of the expected two-thirds law.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
