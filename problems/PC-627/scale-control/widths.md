# A width bound from simultaneous axial superlevel sets

For a fixed positive coupling ratio write $g_i(n)=G_c(ne_i)$ for the three critical free correlations as in [Slabs](slabs.md). Define the volume of the rectangle read off at a **common** threshold $v$ by
$$
 L(v)=\prod_{i=1}^3\#\{n\in\mathbb Z:g_i(|n|)\ge v\},\qquad
 F(v)=\int_v^1 L(u)\,du,\qquad
 E(M)=1+\int_0^1 M\log(1+F(v)/M)\,dv .
$$
All these integrals have finite values for positive arguments by the axial logarithmic bound in [Slabs (6)](slabs.md). The axes need not have power laws. The quantity $F(v)$ sums the excess over $v$ of the majorant $\min_i g_i(|x_i|)$ over all lattice sites.

Write $s=\chi(\beta)$, $b(s)=\chi^{-1}(s)$, and $f_M(s)=s^2/(M^2+s^2)$. Use
$$
 W(M)=\int_0^{\beta_c}f_M(s)\,d\beta,\qquad
 W^{\rm rev}(M)=\int_1^\infty\frac{ds}{2(M^2+s^2)T(s)},\qquad
 d\pi_M=f_M(s)\,d\beta/W(M),
$$
where $T(s)=\sum_{x\ne0}\sum_i J_i P_{x,s}(e_i)$ is the total reverse transition weight of [Domination §4](../thermal-weight/domination.md). Then for $M\ge2$,
$$
 c\le M W^{\rm rev}(M)\le M W(M)\le C E(M),\qquad
 \left\|\frac{d\pi_M}{d\log s}\right\|_\infty
 \le C\frac{E(M)}{M W(M)} .                                      \tag{1}
$$
The density bound holds over **all** levels, including levels far outside a fixed multiple of $M$.

## Proof

By the inverse Aizenman–Graham estimate used in [Thermal bounds §1](../critical-comparison/thermal-bounds.md),
$$
 s^2 b'(s)\le C\sum_x G_s(x)^2
 =2C\int_0^1\sum_x (G_s(x)-v)_+\,dv
 \le 2C\int_0^1 \min(s,F(v))\,dv .                                \tag{2}
$$
Here $G_s$ denotes the row at $b(s)$. The last step uses the row sum and $G_s(x)\le G_c(x)\le\min_i g_i(|x_i|)$ by GKS and coordinate monotonicity. The first bound extends to bounded levels by the positive nearest-neighbor variance in $\chi'$ and $\sum G_s^2\ge1$.

For $y\ge0$ put $u=y/M$. Integrating by splitting at $y$ gives
$$
 M\int_0^\infty\frac{\min(s,y)}{M^2+s^2}\,ds
 =M\left[\tfrac12\log(1+u^2)+u\arctan(1/u)\right]
 \le C M\log(1+u)
$$
with zero at $u=0$. Also
$$
 \sup_{s>0}\frac{s\min(s,y)}{M^2+s^2}\le\min(1,u)\le C\log(1+u).
$$
Integration of (2) with the first kernel, and multiplication by $s/(M^2+s^2)$ with the second, give the upper bounds in (1). For the lower bound, $W^{\rm rev}\asymp W$ by [Domination §4](../thermal-weight/domination.md), and the level formula with disconnection probability at most one gives $W\ge c/M$.

## Two distinct shapes

Let
$$
 P_{\rm ax}=\max\left(2,\limsup_{v\downarrow0}
                   \frac{\log L(v)}{\log(1/v)}\right),\qquad
 \lambda(P)=\frac{P-2}{P-1}.
$$
For $p>P_{\rm ax}$ use $F(v)\le C_p v^{1-p}$ in $E(M)$. Rescale $v=M^{-1/(p-1)}z$ and integrate $\log(1+C_p z^{1-p})$ on the positive half-line. This gives $E(M)\le C'_p M^{\lambda(p)}$. The same estimate holds at any $p>2$ with $L(v)\le C v^{-p}$. At the endpoint $L(v)\le C v^{-2}$, splitting the integral at $1/M$ gives $E(M)=O(\log M)$.

For two fixed shapes $A,B$ write $\lambda_J=\lambda(P_{{\rm ax},J})$. By (1),
$$
 -\lambda_B-o(1)
 \ \le\ \frac{\log(W_A^{\rm rev}(M)/W_B^{\rm rev}(M))}{\log M}
 \ \le\ \lambda_A+o(1).                                          \tag{3}
$$
These constants use only simultaneous axial counts. They satisfy $P_{\rm ax}\le D=\sum_i 1/a_i\le3$ by [Slabs (11)](slabs.md) and the definition of the lower decay powers. In particular, both endpoints of (3) vanish if $P_{\rm ax}=2$ at both shapes, including the joint equality case $D=2$. At any such shape (1) also excludes concentration on sets of log-level measure $O(M^{-\epsilon})$ for every fixed $\epsilon>0$.

For clarity set $m_J(M)=\mathbb E_{\pi_{J,M}}[1-f_M]$ and
$$
 D_n=\frac1{n\log2}\int_2^{2^{n+1}}(m_B(M)-m_A(M))\,\frac{dM}{M}.
$$
By [the signed identity (1)](../thermal-weight/comparison.md), $2n\log2\,D_n$ is the numerator of (3) at $M=2^{n+1}$ up to $O(1)$. Thus $D_n\to0$ when both simultaneous count powers are at most two. If both have $L(v)=O(v^{-2})$, the error improves to $D_n=O(\log(2+n)/n)$. In this latter case the log-width difference is $O(\log\log(3M))$.

The field and thermal powers at $P_{\rm ax}=2$ also follow from [Field counts, Theorems 1–2](../layer-comparison/field-counts.md) since the full superlevel count is at most $L(v)$. This is a sufficient condition on one-dimensional data. The full count can be smaller. No example of a positive three-dimensional shape attaining this threshold is proved here, and (3) leaves a nonzero interval in general.

## A check on what the endpoint assumption controls

In the case $D=2$ with the three bounded upper amplitudes of [Slabs §5](slabs.md), the actual subcritical bubble has order $\log s$. Indeed choose a fixed large $C_0$. At each point with $1+R(x)\le s/C_0$, apply the box profile at the smaller susceptibility $C_0(1+R(x))$ and use monotonicity, as in Slabs (13). Thus $G_s(x)\ge c/(1+R(x))$ there. The lattice count for $R(x)\le u$ is $\prod_i(2\lfloor u^{1/a_i}\rfloor+1)\sim 8u^2$, so each full dyadic annulus at large radius contributes at least a positive constant to the square sum. Conversely $L(v)\le Cv^{-2}$ implies $F(v)\le C/v$ and (2) bounds the bubble itself by $C\log(2+s)$. Therefore
$$
 \sum_x G_s(x)^2\asymp\log s,\qquad \sum_x G_c(x)^2=\infty .
$$
The inverse slope in (2) has only a one-sided comparison with this bubble. In particular this argument does not give $W(M)\asymp(\log M)/M$.
