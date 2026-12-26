# Zero-field control of both thermal sides by one critical row

Take any fixed $J_i>0$ as in [Profiles](profiles.md). Write $G(x)$ for the critical zero-field row, $X(t)=\chi(\beta_c-t)$ for the disordered susceptibility and $m(t)$ for the spontaneous plus magnetization at $\beta_c+t$. Write $V(t)=\prod_{i=1}^3\xi_i(\beta_c-t)$ for the product of the three disordered axial exponential lengths. The distance $t$ is in inverse temperature. Put
$$
 B(s)=\sum_{G(x)\ge s} G(x)^2,\qquad
 S_q(v)=\sum_x G(x)^2\min\{1,(G(x)/v^2)^q\}\quad(q>1).
$$
The weak cubic count in [Field counts (6)](../layer-comparison/field-counts.md) ensures finiteness at each $v>0$. The case $q=3$ is exactly $S_J(v)$ in [Finite scores](finite.md).

For every fixed $q>1$, for sufficiently small $t>0$,
$$
 \boxed{\quad tX(t)+\frac{m(t)^2}{t}+\frac{X(t)^2}{V(t)}\le C_{J,q}\,S_q(\sqrt t).\quad}       \tag{1}
$$
In particular at $t=4^{-n}$ the right side for $q=3$ is comparable, up to constants depending on $J$, to $\prod_{j=1}^{n-1}r_{J,j}$ by the summable errors of [Finite scores (3)](finite.md). This is an upper bound at the same scale on both sides. There is no matching lower bound here.

For every real $p>2$ and fixed sufficiently small $t_0>0$ we also have
$$
 \boxed{\quad
 \int_0^{t_0} t^{p-3}\left(tX(t)+\frac{X(t)^2}{V(t)}\right)\,dt+
 \int_0^\infty m(t)^{2p-2}\frac{dt}{t^2}
 \le C_{J,p,t_0}\sum_x G(x)^p .\quad}                              \tag{2}
$$
In particular a finite critical $\ell^p$ sum at a borderline power still implies convergence of both integrals at that power. No exponent or shape regularity assumption is used.

## 1. Susceptibility

Write $b(u)$ for inverse temperature at susceptibility $u$ and take $U=X(t)$. For $u\ge U$ the inverse of the [Aizenman–Graham differential bound in Aizenman and Fernández, (5.31) and Appendix A](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=42), as used in [Field counts (17)](../layer-comparison/field-counts.md), gives
$$
 b'(u)\le C_J u^{-2}\sum_x G_{b(u)}(x)^2
 \le C_J \big[B(s(u))/u^2+s(u)/u\big]
$$
at every positive cutoff $s(u)$. Indeed on the large entries of $G$ use $G_{b(u)}\le G$, and on the others use $G_{b(u)}^2\le s(u)G_{b(u)}$ and the row sum $u$. The input applies to a translation-invariant ferromagnet of finite total strength, with the temperature kept in a compact positive range approaching the transition from below.

Choose $s(u)=s_0(U/u)^{1/q}$. For one entry $g=G(x)$, its contribution to the integral of the first term before $C_J$ is
$$
 g^2\int_U^\infty \mathbf1_{\{g\ge s_0(U/u)^{1/q}\}}\frac{du}{u^2}
 =\frac{g^2}{U}\min(1,(g/s_0)^q).
$$
The integral of $s(u)/u$ is $qs_0$. Tonelli and $b(u)\uparrow\beta_c$ give
$$
 t\le C_J[S_q(\sqrt{s_0})/U+qs_0].
$$
Set $s_0=t/(2qC_J)$ to absorb the last term. A fixed rescaling satisfies $S_q(av)\le\max(1,a^{-2q}) S_q(v)$, proving the first part of (1). This variable cutoff avoids integrating a fixed $s/u$ over an increasing range of levels.

For the length term, the plane-tail estimate in [Field counts §6.2](../layer-comparison/field-counts.md) puts at least $(1-6e^{-4})X(t)$ of the row sum inside the box $|x_i|<\lceil4\xi_i\rceil$. The estimate follows there from reflection positivity in each coordinate separately. Since the lengths are bounded below near criticality, this box contains at most $C_J V(t)$ sites. By Cauchy–Schwarz and the same bubble split at $s=t$,
$$
 X(t)^2/V(t)\le C_J\sum_x G_{\beta_c-t}(x)^2
 \le C_J[B(t)+tX(t)]\le C_{J,q}S_q(\sqrt t).
$$

For (2) choose $q=p$. Integrate the two disordered bounds with weight $t^{p-3}dt$. Extending the upper endpoint of the majorant to infinity, each entry contributes
$$
 g^2\int_0^\infty t^{p-3}\min\{1,(g/t)^p\}\,dt
 =g^p\left(\frac1{p-2}+\frac12\right).
$$

## 2. Spontaneous magnetization

Let $h(v)$ be the inverse critical field and $A=2\sum_i J_i$. The fixed-mean comparison [Field counts (16)](../layer-comparison/field-counts.md), following [Aizenman and Fernández, Appendix B](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=54), gives $h(m(t))\le A t m(t)$ for all $t>0$. The upper bound of [Profiles (1)](profiles.md) implies
$$
 v^3/h(v)\le C_q S_q(v)
$$
since the continuous cutoff there is bounded by a constant times $\min(1,u^{-2q})$ at argument $u$. Thus $m(t)^2/t\le A C_q S_q(m(t))$. By the [mean-field lower bound in Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9), $m(t)\ge c_J\sqrt t$ near criticality. Monotonicity and the rescaling bound for $S_q$ prove the remaining part of (1).

By concavity of the critical magnetization curve and its zero value at zero, $h(v)/v$ is nondecreasing. Thus $m(t)\ge v$ implies $t\ge h(v)/(Av)$. Integrating the layers of $m(t)^{2p-2}$ gives
$$
 \int_0^\infty m(t)^{2p-2}\frac{dt}{t^2}
 \le A(2p-2)\int_0^1 \frac{v^{2p-2}}{h(v)}\,dv
 \le C_{J,p}\sum_x G(x)^p ,
$$
where the final bound is [Profiles (2)](profiles.md) at weight $v^{2p-4}$. This completes the proof.

The constants can depend on the shape. Equations (1)–(2) are necessary restrictions on possible thermal behavior. A common upper bound alone cannot identify two exponents.
