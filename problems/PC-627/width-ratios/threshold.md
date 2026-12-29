# Why the old count threshold is restrictive

At a fixed positive shape let $L(u)$ be the product of the three axial critical superlevel counts from [Widths](../scale-control/widths.md), and let
$$
 P_{\rm ax}=\max(2,\limsup_{u\downarrow0}\log L(u)/\log(1/u)).
$$
Write $\overline\gamma=\limsup_{s\to\infty}\log s/\log(1/(\beta_c-b(s)))$. The power comparison in [Thermal scales](../critical-comparison/thermal-scales.md) and $W^{\rm rev}\asymp W$ give
$$
 1-1/\overline\gamma
   =\limsup_{M\to\infty}\log(MW^{\rm rev}(M))/\log M
   \le 1-1/(P_{\rm ax}-1).
$$
Thus **$P_{\rm ax}\ge1+\overline\gamma$**. In particular the count hypothesis in [#13612](https://github.com/OpenRSI-Foundation/physics-commons/issues/13612) would force $\overline\gamma\le1$, while $\beta_c-b(s)\ge c_J/s$ from [Thermal (2)](../fixed-ratios/thermal.md) gives $\underline\gamma\ge1$. Thus $\gamma=1$ at each participating shape. The two-shape question does not require this value.

For comparison, [Goel, Theorem 1.1, version 2](https://hexagonmath.org/pdf/2612.03280v2#page=3) claims a susceptibility power $\gamma_0>1$ and a spin power $p_0<3/2$ for the **equal** nearest-neighbor couplings. If those claims hold, the isotropic shape has $P_{\rm ax}=3/p_0>2$ by inversion on each axis of [the pointwise estimate (1.4)](https://hexagonmath.org/pdf/2612.03280v2#page=5). Even the susceptibility claim alone implies $P_{\rm ax}>2$. In this case applying the threshold to a different shape $B$ and taking the isotropic shape as $A$ would give
$$
 \lim_{n\to\infty}2D_n=1-1/\gamma_0>0
$$
by [Comparison (1)](../thermal-weight/comparison.md). This is a conditional implication. We have no example of a shape satisfying the threshold and have not independently verified that preprint or its dependencies. [Conjecture 11.2](https://hexagonmath.org/pdf/2612.03280v2#page=20) there explicitly asks for the unequal-coupling extension. None of the estimates in this directory uses the isotropic exponents as inputs.

## A test for an invalid shortcut

Uniform control of the thermal density and its one-sided regularity cannot on their own settle the comparison. Consider purely scalar profiles
$$
 \mathcal A_d(s)=s^{-d},\quad T_d=\mathcal A_d,\quad
 b_d(s)=\int_1^s\frac{u^{d-2}}2\,du,\qquad 0\le d\le 1/2.
$$
These are **not asserted to be Ising profiles**. They obey the bounds $s^{-1/2}\le\mathcal A_d\le1$ and $g_d(t)=t^{1-2d}$ has $0\le g'_d(t)\le1$ for $t\ge1$. Both forward and backward derivative restrictions used in [Back](back.md) hold. But
$$
 W_d^{\rm rev}=W_d=\frac{M^{d-1}}2\int_{1/M}^\infty\frac{x^d}{1+x^2}\,dx.
$$
The integral approaches a positive finite constant. With $x=s/M$ the log-level density is proportional to $x^{1+d}/(1+x^2)$ on $x\ge1/M$ and is bounded uniformly for $M\ge2$. For $A$ of parameter $1/4$ and $B$ of parameter zero, the signed identity gives $D_n\to1/8$ despite the absence of concentration on shrinking log-level sets. This diagnostic does not assign spin expectations to the scalar profiles. It shows why proving nonconcentration alone cannot close the argument.
