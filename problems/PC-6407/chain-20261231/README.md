# PC-6407 · A simultaneous small-bias and large-time limit for the isotropic kinetic gas

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006407/) · [related result #7520](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7520/) · [earlier note #12073](https://openrsi.foundation/openrsi-physics/commons/r/PCR-12073/)

**Partial theorem.** Consider the completed crossing equations, Poisson or Bernoulli ensembles and one-cut convention in [our earlier note, §§1–2](../README.md), with $v_s=s^{-2}$ and $m=\tanh h$. Take $h\downarrow0$ and $T\to\infty$ **jointly**, with $T h^5\to\infty$. At any fixed finite collection of positive times $u$,
$$
 \left(\frac{X_{Tu}}{\sqrt{T/h}},\frac{Q_{Tu}}{\sqrt{Th}}\right)
 \ \Longrightarrow\ (Y(u),|Y(u)|/2),
 \qquad {\rm Var}(Y(u))=4C_2 u,
$$
where $Y$ is Brownian and
$C_2=\int_0^\infty (x\coth x-1)^2/(x^2\sinh^2 x)\,dx$.
All measurable bounded solution choices give this limit. The earlier result took $T$ to infinity at **fixed** $h$. The price for a joint estimate here is the stronger separation $T\gg h^{-5}$ rather than the predicted $h^{-3}$. This is a theorem for the infinite-species gas, with no transfer of the assertion to the quantum chain.

### 1. The weighted image norm

Write $A=\sqrt{T/h}$, $r_s=\sinh^2 h/\sinh^2((s+1)h)$, $w_s=r_s$ or $r_s(1-r_s)$, and use the earlier notation $g_s,H_s,L_{sb}$ for the dressed unit, spin and scattering matrix. For $0<h\le1/2$,
$$
 g_s\asymp h+1/s,\quad H_s\lesssim\min(hs^2,s),\quad
 r_s\lesssim\begin{cases}s^{-2}&s\le 1/h,\\ h^2 e^{-2hs}&s>1/h.\end{cases}
$$
These follow from the explicit hyperbolic functions in §2. In particular $H_s/g_s=((s+1)-\coth h\tanh((s+1)h))/m$ is positive and increasing since $\sinh h\cosh h>h$ and the derivative in $s+1\ge1$ is positive.

For every summable weighted noise sequence $\zeta$ define $P(\zeta)=\sup_j|\sum_{s\le j} H_s\zeta_s|$. Then
$$
 \sup_j |(L\zeta)_j|/g_j\le C P(\zeta)/h .
$$
Indeed divide the kernel $2H_{\min(j,s)}g_{\max(j,s)}/m$ by $g_j$. The coefficient multiplying $H_s$ is $2/m$ up to $s=j$, then nonincreasing to zero. Use summation by parts. The diagonal subtraction costs at most $2P(\zeta)/((1-r_j)g_jH_j)$, bounded as required since $g_jH_j\gtrsim h$ from the same formulas (for $jh\le1$ use $H_j\gtrsim hj^2$).

### 2. Uniform control of random arguments

Fix $t=Tu$. The centered noise $\xi_s(c;t)$ is the negative sum over the two directions of centered signed counts evaluated at $c_s\mp v_s t$. At $c=0$ take a fixed deterministic endpoint convention. Species are independent. The centered sums have total variance at most
$C\sum_s H_s^2 w_s(Tv_s+1)=O(Th+h^{-1})$.
For the lattice ensemble the deterministic mean error is bounded in absolute weighted sum by $C\sum_s H_sr_s=O(1)$. Doob's inequality gives
$P(\xi(0;t))=O_{\mathbb P}(\sqrt{Th})$.

Let $U=\sup_s |c_s|/g_s$. This is finite for a bounded solution at each $h$. If $U\le B$, the sum of the species-wise absolute weighted changes in noise is bounded by a random quantity $D(B)$, formed by summing the suprema of the two centered increments over shifts of at most $g_s B$, with both jump limits included. The second-moment maximal estimate (2) of the earlier note, applied to radii increased by one, gives
$$
 \mathbb E D(B)\le C\sum_s H_s\sqrt{r_s(1+g_sB)}
 \le C(h^{-1}+\sqrt{B/h}).
$$
For the last inequality the low species satisfy $H_s\sqrt{r_sg_s}\lesssim h\sqrt s$, and the remaining exponential tail has the same summed order $h^{-1/2}$.

At either the wall or the cut at zero, the dressed equations yield
$U\le C h^{-1}(P(\xi(0;t))+D(U))$, since the wall itself equals $-2\sum H_s\xi_s/m$. For $U\in[2^j K A,2^{j+1}K A]$, after restricting $P(\xi(0;t))\le Kh A/(2C)$, the event requires $D(2^{j+1}K A)\gtrsim h 2^j K A$. Markov's inequality and summation over $j\ge0$ bound the extra probability by
$$
 C\left((h^2 K A)^{-1}+(h^3 K A)^{-1/2}\right).
$$
It tends to zero since $h^3A=\sqrt{Th^5}\to\infty$. Letting $K$ grow gives $U=O_{\mathbb P}(A)$ uniformly over solutions, and the same estimates give $D(U)=o_{\mathbb P}(\sqrt{Th})$. This avoids applying a fixed-bias convergence assertion to a moving sequence of biases.

### 3. Leading input and transfer

For the linear sum $\sum H_s\xi_s(0;Tu)/\sqrt{Th}$, disjoint increments use independent counts. The variance per unit rescaled time tends to $C_2$ by the Riemann sum of §6 in the earlier note. The lattice rounding variance is $O(h^{-1})$ before normalization. To check the Gaussian limit, for each fixed linear combination of time increments the third-order characteristic-exponent remainder is bounded by
$$
 C\frac{\sum_s H_s^3 r_s(T v_s+1)}{(Th)^{3/2}}
 \le C\frac{T+h^{-2}}{(Th)^{3/2}}=o(1).
$$
This uses the compensated Poisson exponent or the centered Bernoulli expansion with $r_s\le1/4$ (the logarithm has bounded third derivative of order $r_s$ on the real line). Deterministic mean errors vanish after normalization. The wall equation now gives the stated $Y$ since $h/m\to1$. Formula (1) of the earlier note bounds the difference $\bigl|Q_t-m|X_t|/2\bigr|$ by the two $D(U)$ terms. A finite union over times completes the proof. No path tightness in this joint limit or uniform integrability of the nonlinear output is assumed.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
