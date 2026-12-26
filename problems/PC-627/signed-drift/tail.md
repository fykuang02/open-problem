# A tail bound under the original level law

This sharpens the integrated estimate in [Loss (1)](loss.md). At a fixed positive shape $J$ let $s=\chi>1$, $G_s(x)=G_{b_J(s)}(x)$, $L_s(x)=\partial_s G_s(x)$ and $Z(s)=\max_i\xi_i(b_J(s))$. Write $\mathcal A(s)=\sum_i J_i A(e_i)$ and $B(s)=T_J(s)/\mathcal A(s)$ as in [Kernel §4](kernel.md), with all disconnection probabilities evaluated at level $s$. For $M=2^{n+1}$, $U=\log M$, put
$$
 W=W_J(M),\qquad a_U=-\frac{\log W}{U},\qquad
 d\pi(s)=\frac{ds}{2W(M^2+s^2)\mathcal A(s)},\qquad
 E=\log\frac{W}{W_J^{\rm rev}}=-\log\mathbb E_\pi(1/B).
$$
All constants below may depend on $J$. For every $b\ge2$,
$$
 \boxed{\quad W\,\pi\{B\ge b\}\le\frac{C_J}{b^{3/2}\sqrt M}.\quad}       \tag{1}
$$
Consequently
$$
 0\le E\le \min\left\{\frac23(a_U-1/2),\,1-a_U\right\}U+O_J(1)
       \le U/5+O_J(1).                                                \tag{2}
$$

## Proof

For $r(x)=\|x\|_\infty$ and $R\ge1$ the [weak cubic count (6)](../layer-comparison/field-counts.md) and Griffiths monotonicity give, uniformly in $s$,
$$
 \sum_{r(x)\le R}G_s(x)\le\int_0^1\min(CR^3,C_J u^{-3})\,du
 \le C'_J R^2,\qquad
 \sum_{1\le r(x)\le R}\frac{G_s(x)}{r(x)}\le C''_J R.
$$
For the second bound sum over shells $2^j\le r(x)<2^{j+1}$ with $j\ge0$ and $2^j\le R$. The sum is zero for $R<1$.

Let $I=[m,2m]$, $m\ge1$, and $S=I\cap\{B\ge b\}$. By [Kernel (2), (5) and the proof of (5)](kernel.md), $L_s$ is a probability law on nonzero sites and
$$
 B(s)-1\le 2 Z(s)\sum_{x\ne0}\frac{L_s(x)}{r(x)},\qquad
 \int_I B(s)\,ds\le C_J m .
$$
Split $S$ at $Z(s)=z$ with $z=\sqrt{mb}$. On the part with $Z>z$ the integral of $B/Z$ is at most $C_J m/z$. On the part with $Z\le z$ set $R=8z/b$. The terms with $r(x)>R$ in the bound on $B-1$ cost at most $2z/R=b/4$. Since $1+b/4\le 3B/4$ on $S$,
$$
 \frac{B(s)}{Z(s)}\le 8\sum_{1\le r(x)\le R}\frac{L_s(x)}{r(x)}
 \qquad(s\in S,\ Z(s)\le z).
$$
Integrate the right side over all of $I$. Nonnegativity and $\int_I L_s(x)\,ds=G_{2m}(x)-G_m(x)$ bound the result by $C_J R$. At $m=1$ take the right limit. Hence
$$
 \int_S\frac{B(s)}{Z(s)}\,ds\le C_J(m/z+z/b)\le C'_J\sqrt{m/b}.
$$

Now $1/\mathcal A(s)\le C_J s/Z(s)$ by [Thermal §2](../fixed-ratios/thermal.md) and $\chi'=2s^2\mathcal A(s)$, extending the constant over bounded levels by monotonicity of $Z$ and positivity of $\mathcal A$, including its positive limit at $s=1$. Use $1\le B/b$ on $S$ and sum over $m=2^k$, $k\ge0$. This gives
$$
 W\,\pi\{B\ge b\}
 \le \frac{C_J}{b^{3/2}}\sum_{m=2^k,\ k\ge0}
                   \frac{m^{3/2}}{M^2+m^2}
 \le \frac{C'_J}{b^{3/2}\sqrt M}.
$$
Below $M$ sum $m^{3/2}/M^2$, and from $M$ onwards sum $m^{-1/2}$. Both series are geometric. This proves (1).

By $1/\mathcal A(s)\le C_J\sqrt s$ from [Thermal §2](../fixed-ratios/thermal.md), integration gives $W\sqrt M\le C_J$. Choose $b=(C_0/(W\sqrt M))^{2/3}$ with $C_0$ large enough that $b\ge2$ and (1) gives $\pi\{B\ge b\}\le1/2$. Thus $e^{-E}\ge1/(2b)$. This gives the first upper bound in (2). The other follows from $W_J^{\rm rev}\ge c_J/M$ in [Kernel (9)](kernel.md). The two affine bounds meet at $a_U=4/5$. Since each loss is nonnegative, $|E_A-E_B|\le U/5+O_{A,B}(1)$ for two fixed shapes. Comparison of their reverse widths remains open.
