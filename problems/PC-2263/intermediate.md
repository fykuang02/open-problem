# Intermediate spatial moments and momentum norms

This extends [the response estimates](lower.md), including their localization in dyadic time. Use the same assumptions and notation. Take $2\le p\le\infty$, $\sigma=1/p$, $s=2-2\sigma$, and define
$$
 F(k,t)=\frac{\sqrt{2\chi(1-\widehat f_t(k))}}{|1-e^{ik}|},
 \qquad A_p(t)=\|F(\cdot,t)\|_{L^p(dk/(2\pi))},
 \qquad L_p(t)=A_p(t)^{1/(1-\sigma)}.
$$
Thus $L_\infty=B$ and $L_2=V$. Define $d$ to be the root in $(5/8-\sigma,3/4-\sigma)$ of
$$
 P(d)=(4\sigma-8)d^2+(4\sigma^2-20\sigma+19)d-8\sigma^2+18\sigma-9.
$$
The two endpoint values are $-1/4-31\sigma/16+3\sigma^2/2<0$ and $3/4-7\sigma/4+\sigma^2>0$, giving existence and uniqueness. Write $\beta=d+\sigma$, $\gamma_p=d/(1-\sigma)$. For every sufficiently large dyadic $R$, some dyadic $t$ satisfies
$$
 R^{2\beta-1}\le t\le R^{(\sigma+1/2)/(1-d)},\qquad
 L_p(t)\ge c_p\, t^{\gamma_p}(\log t)^{-2/(1-\sigma)}.              \tag{M1}
$$
The time may depend on $p$. In particular $p=4$ gives $\gamma_4=0.600839\ldots$ for $s=3/2$. The endpoints reproduce (L11).

The same conclusion holds with $L_p(t)$ replaced by $(\sum_x |x|^s|C(x,t)|)^{1/s}$. Indeed
$$
 F(k,t)^2=\sum_x C(x,t)\frac{\sin^2(kx/2)}{\sin^2(k/2)}.
$$
The ratio has $L^{p/2}$ norm at most $C_p |x|^{2-2/p}$ by integrating the bound $\min(x^2,C/k^2)$, or taking its supremum. Apply the triangle inequality. This uses no real-space sign assumption.

## Proof of (M1)

For coefficients supported on at most $C r$ sites, Parseval as in (L2) and momentum-space Hölder give
$$
 \left\|\sum_i b_i I_i(u)\right\|_2
 \le A_p(u)\|\widehat b\|_{L^{2p/(p-2)}}
 \le C r^\sigma A_p(u)\|b\|_{\ell^2}.
$$
The second inequality interpolates the Fourier $L^2$ and supremum bounds. Also, at $v\ge1$,
$$
 B(v)\le C v^\sigma A_p(v)+C e^{-cv}.
$$
In fact $F^2$ is the integrated current covariance transform. Dropping frequencies $|x|>C_0 v$ costs $O(e^{-cv})$ uniformly by the locality estimate in Section 5 of lower.md. A trigonometric polynomial of degree $N$ has supremum bounded by $C N^{2/p}$ times its $L^{p/2}$ norm, since Bernstein's derivative inequality keeps the absolute value at least half its maximum on an interval of length $c/N$.

Suppose throughout the stated dyadic window that $A_p(u)\le\rho u^d/(\log R)^2$ with $0<\rho\le1$ to be fixed. The logarithms of $u$ and $R$ are comparable here. We have $B(u)\le C u^\beta$ in the window, and use $B(u)\le Cu$ below it. Write $a=2\beta-1$ and $U$ for the largest dyadic time in the window. Section 6 of lower.md now applies to the derivative estimate without change, since it uses only these bounds, $1/2<\beta<3/4$ and $a=2\beta-1$. In particular
$$
 \|(\alpha_u-1)Q_R\|_2\le C(\log R)^2
 \begin{cases}
 u^\beta & R^a\le u\le R,\\
 uR^{\beta-1}&R\le u\le U .
 \end{cases}
$$
The sum of the absolute dyadic changes of $G_R$ below $R$ is $O(R^{a-1/2}+(\log R)^2 R^{2\beta-3/2})=o(1)$.

For $R\le u\le U$ repeat Section 2.2 of lower.md. For the smooth spin sum $X$ associated to a product at separation scale $r$, the gradient has $\ell^2$ norm $O(r^{-1/2})$ on $O(r)$ sites. The weighted current estimate therefore gives
$$
 \|(\alpha_u-1)X\|_2\le C r^{\sigma-1/2}u^d .
$$
As in Section 6 take tracial exponent $P_*=\max(8,\log R)$ for the unchanged factor and $2P_* /(P_*-2)$ for the increment. Interpolation with $Cr$ costs only a constant relative to the displayed bound and the unchanged factor costs $C\sqrt{P_* r}$. The $O(R/r)$ products, with uniformly summable Fourier weights at each translate, thus cost at most $C\sqrt{P_*}Rr^{\sigma-1}u^d$. Sum from $r_0=(Ru^{2d})^{1/m}$ upward over dyadic multiples, where $m=3-2\sigma$. Adding the omitted strip bound $C\sqrt{Rr_0}$ gives
$$
 \|(\alpha_u-1)Q_R\|_2\le C\sqrt{P_*} R^{(2-\sigma)/m}u^{d/m}.
$$
If $r_0>R$ the static estimate suffices.

Finally the source satisfies $\|I_h(u)\|_2\le C\rho R^{\sigma-1/2}u^d/(\log R)^2$. Consequently $|G_R(U)|\le C\rho/(\log R)^2$ by the chosen upper endpoint. The telescoping identity preceding (L7) bounds each absolute change at $R\le u<U$ by
$$
 C\rho\min\{u^d R^{d+2\sigma-3/2},\ 
                   R^{\sigma+1/(2m)}u^{(1+1/m)d-1}\}.
$$
The first power of $u$ is positive and the second negative by $d<3/4-\sigma$. The entries agree at $u=R^q$ with
$$
 q=\frac{2-\sigma+(1-d-\sigma)m}{m-d},\qquad
 dq+d+2\sigma-3/2=\frac{P(d)}{2(m-d)}=0 .
$$
Both geometric series are thus bounded in sum by $C_p\rho$. Taking $\rho$ sufficiently small contradicts $G_R(1)\to1/8$, proving (M1).
