# Separated bilocal legs and an all-scale signed spin bound

A new argument for [PC-14065](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) using the [compact bilocal identity](../../yangian/README.md) and the methods of [Hexagon 2612.04305v1, §§2–3](https://hexagonmath.org/pdf/2612.04305v1). This draft replaces the short-time part of the doubling argument. Two spatially separated packets make the short-time overlap essentially constant and eliminate the high-moment cost. No assumption on a hydrodynamic scaling function, Drude weight or the signs of spatial correlations enters.

## 1. What follows

As in the linked note take $H=\sum_i\mathbf S_i\cdot\mathbf S_{i+1}$, $S^a=\sigma^a/2$, product trace $\omega$ and $U_t$ the Heisenberg evolution. Put $J_i=\mathbf S_i\times\mathbf S_{i+1}$, $B_i(t)=\int_0^t U_v J_i\,dv$ with vector components indexed by superscripts, and use translation fibers with squared norm $\|A\|_k^2=\sum_x e^{-ikx}\omega(A^\dagger\tau_x A)$ for centered densities. Use the abbreviations

$$
 j=J_0^z,\quad X(t)=\|B_0^z(t)\|_0,\quad H_*(T)=\sup_{0\le v\le T} X(v),\quad
 A(T)=T\sqrt{m_0(1/T)},\qquad m_0(s)=\left(j,\frac{s^2}{s^2+L_0^2}j\right)_0 .
$$

Here $U_t=e^{it L_0}$ in the zero fiber. In particular $A(T)$ is nondecreasing. By continuity and the momentum estimate (2) in the [earlier note](../../yangian/README.md),

$$
 X(t)^2=\sum_{x\in\mathbb Z} x^2 \omega(S^z_0 U_t S^z_x),\qquad
 \|B^a_0(t)\|_k\le X(t)+3|k|\int_0^t X(v)\,dv .
 \tag{1}
$$

The first equality is a signed sum. Define $\gamma=(3-\sqrt3)/2$ and $\theta=\sqrt3-1$. For some $c,\rho>0$ and **every** sufficiently large $T$ the following hold.

* $A(T)\ge c T^{3/5}$, equivalently $m_0(s)\ge c^2s^{4/5}$ at every sufficiently small positive frequency parameter. A subset of $[T,2T]$ of measure at least $\rho T$ satisfies $X(t)^2\ge c' T^{6/5}$.
* At one of the two scales $u=T$ or $u=T^\theta$ one has $A(u)\ge c u^\gamma$. On a subset of $[u,2u]$ of measure at least $\rho u$ the signed second moment is at least $c' u^{3-\sqrt3}$. No logarithmic factor is lost.
* There is a dyadic $t$ in $[T^{1/3},T]$ with $X(t)^2\ge c' t^{3-\sqrt3}$.

This does not prove the expected exponent $4/3$ or identify a domain-wall profile. The total current is spatially summed and normalized per square root of volume. The bounds do not directly apply to a single bond.

## 2. The shifted smoothing

Let $l$ be a large integer, $w$ the convolution of two uniform probabilities on $\{0,\dots,l-1\}$, and $\bar F_i=\sum_u w_u F_{i+u}$. Choose $d=Dl$ with a sufficiently large fixed integer $D$. Write $\mathbb E$ for expectation over independent $u,v$ of law $w$ and $h=\pm d$ with equal probabilities. With $P_i=S_i^x$, $Q_i=S_i^y$ and $E\circ F=(EF+FE)/2$, put

$$
 a_r=\operatorname{sgn}r-\mathbb E\operatorname{sgn}(r+u-v-h),
 \qquad Z_l=\sum_r a_r P_0\circ Q_r .
$$

The convention is $\operatorname{sgn}0=0$. The kernel is odd, agrees with $\operatorname{sgn}r$ for $|r|<d-2l$, and vanishes for $|r|>d+2l$. Pauli orthogonality gives $\|Z_l\|_0\le C\sqrt l$ and $(j,Z_l)_0=1/8$ exactly. In the zero fiber,

$$
 (U_t-1)Z_l=\mathbb E_h\left[
 \bar B_0^x(t)\circ U_t(\bar Q_h+\bar Q_{h+1})
 -(\bar P_0+\bar P_1)\circ\bar B_h^y(t)\right].
 \tag{2}
$$

Indeed, in the differentiation proof of (3) in the [earlier note](../../yangian/README.md), replace the second spin field in the smoothed product by its translate by $h$. More explicitly $a_r-a_{r-1}$ equals $\delta_{r0}+\delta_{r1}$ minus the expected sum of the two Kronecker symbols with argument $r+u-v-h$. The first terms give the contact gradients with zero fiber norm. The translated terms give $\mathbb E_h[\bar J_0^x\circ(\bar Q_h+\bar Q_{h+1})-(\bar P_0+\bar P_1)\circ\bar J_h^y]$ for the derivative at zero. Differentiating the stated right side adds to the evolved derivative the average of

$$
 \bar B_0^x(t)\circ U_t(\bar J^y_{h-1}-\bar J^y_{h+1})
 +(\bar B^x_{-1}(t)-\bar B^x_1(t))\circ U_t\bar J^y_h,
$$

which vanishes by translation. This proves (2).

For $|t|\le l$, the separation gives

$$
 \left|(j,(U_t-1)Z_l)_0\right|\le C e^{-c l},\qquad
 D_l(t):=\|(U_t-1)Z_l\|_0 \le C H_*(l)/\sqrt l .
 \tag{3}
$$

Here are the locality details. Negative times obey the same bounds, since $X(-t)=X(t)$ by the cocycle and unitarity, and locality uses the absolute time. Approximate each factor of a product in (2) by its trace conditional expectation on its original interval enlarged by $R=\lfloor d/5\rfloor$ sites at each end. Since each original interval has length at most $2l+2$, the enlarged intervals are disjoint and separated by more than two sites. The Lieb–Robinson bound for a single bond or spin, summed with probability weights and integrated when necessary, gives operator norm error at most $C(1+l)^2 e^{v_0 l-c_0 R}$ for a product. The norms of the conditional expectations are contracting in the ordinary tracial $L^2$. All factors are centered. The truncated product has zero inner product with every translate of $j$ by independence of the untouched factor. Its ordinary tracial norm factors. To bound the remaining tail in fiber norm telescope over successive enlargements from $R$ upwards, centering products if needed. Each successive difference costs at most $C\sqrt{d+R'}(1+l)^2 e^{v_0 l-c_0 R'}$ at enlargement $R'\ge R$ by the interval-to-fiber inequality $\|F\|_0\le\sqrt{2r}\|F\|_{2,\omega}$ for centered densities in intervals of length $r$. Take $D$ large enough so that the sum is exponentially small.

The spin factor has ordinary tracial norm $O(l^{-1/2})$. For the current factor, Parseval and (1) give

$$
 \|\bar B_0^a(t)\|_{2,\omega}\le C(\|w\|_2+t\|\nabla w\|_2)H_*(l)
 \le C H_*(l)/\sqrt l ,
$$

using $\|w\|_2\le1/\sqrt l$, $\|\nabla w\|_2\le2/l^{3/2}$ and $|k|\le(\pi/2)|1-e^{ik}|$ for $|k|\le\pi$. The truncated product occupies an interval of length $O(l)$, so taking the fiber norm costs at most $C\sqrt l$. The exponential error is absorbed since $H_*(l)$ is bounded below by a positive constant for large $l$. This proves (3).

## 3. Two scales instead of a short-time sum

Write $b(t)=(B_0^z(t),Z_l)_0/t$. For $0<t\le l$ the first bound of (3) implies $|b(t)-1/8|\le C e^{-c l}$ by moving the evolution to the other argument. From $B(2t)=B(t)+U_t B(t)$,

$$
 |b(2t)-b(t)|\le X(t) D_l(t)/(2t).
$$

Choose $t_0=T/2^n\in(l/2,l]$ for $T\ge l$. By unitarity $D_l(2^i t_0)\le 2^iD_l(t_0)$. Consequently

$$
 1\le C\left[
 \sqrt l\,X(T)/T+
 \frac{H_*(l)}{l^{3/2}}\sum_{i=0}^{n-1} X(2^i t_0)
 \right].
 \tag{4}
$$

For the all-scale applications the sum can be bypassed **without any logarithm**. Decompose the full integral into $2^n$ blocks of length $t_0$. At the level of unnormalized pairings,
$$
 T[b(T)-b(t_0)]
 =\sum_{i=0}^{2^n-1}
 (B_0^z(t_0),(U_{-i t_0}-1)Z_l)_0 .
$$
Expand $U_{-i t_0}-1=\sum_{q=1}^i U_{-(i-q)t_0}(U_{-t_0}-1)$ and sum first over $i\ge q$. Each such inner sum equals
$(B_0^z((2^n-q)t_0),(U_{-t_0}-1)Z_l)_0$ by the cocycle law. Dividing by $T$ gives the bound $H_*(T)D_l(t_0)/t_0$. Thus

$$
 1\le C\left[\sqrt l\,X(T)/T+ H_*(T) H_*(l)/l^{3/2}\right].
 \tag{5}
$$

Only an endpoint increment estimate on the shorter scale was used.

## 4. Consequences

The spectral formula for the primitive gives $H_*(T)\le\sqrt8 A(T)$. Also $\int_T^{2T} X(t)^2dt/T\ge c A(T)^2$, since the spectral multiplier $T^2\int_1^2 4\sin^2(u\lambda T/2)/(\lambda T)^2\,du$ is bounded below by $cT^2/(1+(\lambda T)^2)$. The bound follows by continuity and positivity on compact sets and integrating the cosine explicitly at large frequency. A fixed positive fraction of the interval therefore has $X(t)\ge c' A(T)$.

In (5) take $l=\lfloor T^{4/5}\rfloor$ and use monotonicity of $A$. Then $1\le C(A(T)/T^{3/5}+A(T)^2/T^{6/5})$. This proves the first assertion. Next take $l=\lfloor T^\theta\rfloor$. If both $A(T)<\eta T^\gamma$ and $A(T^\theta)<\eta T^{\theta\gamma}$, (5) yields $1\le C(\eta+\eta^2)$, impossible for a sufficiently small fixed $\eta$. Here $\theta/2+\gamma-1=\gamma+\theta\gamma-3\theta/2=0$.

For the dyadic assertion let $T_0$ be the largest power of two at most $T$, $l$ the largest power of two at most $T_0^\theta$. Suppose $X(t)\le\eta t^\gamma$ for all dyadic $T^{1/3}\le t\le T$. For real times through $l$, stopping the binary decomposition below $T^{1/3}$ and using subadditivity gives $H_*(l)\le C(\eta l^\gamma+T^{1/3})$. Since $\theta\gamma>1/3$, this is at most $C'\eta l^\gamma$ for sufficiently large $T$. In (4) with terminal time $T_0$ and $t_0=l$, all the sampled times are in the given window. Summing the geometric progression gives $1\le C(\eta+\eta^2)$ as before. This proves the last assertion.

## 5. Current gap

The linear bound for accumulated changes beyond the shorter scale is the loss in (5). A power law $H_*(v)\asymp v^\gamma$ with $\gamma=(3-\sqrt3)/2$ is consistent with the exponents of that inequality. The argument alone cannot force $H_*(v)$ to grow like $v^{2/3}$.

## 6. A trade-off with the single-cut variance

Write $W(T)=\int_0^\infty e^{-u}\|B_0^z(Tu)\|_{2,\omega}^2\,du$. The [single-cut estimate (6)–(7)](../../cut/README.md) gives for $l/2\le t\le T$,

$$
 D_l(t)\le C\sqrt{(t/l+\log(2T))W(T)}+C(l+t)^{-3}.
$$

Indeed its spatial product proof applies to either translate $h$ in (2). The support enlargement now has diameter $O_D(l+t)$, and a common translation of one spin or current field leaves its single-axis joint law and its individual norms unchanged. For the ordinary current norm use convexity and $\|B_0^a(t)\|_{2,\omega}^2\le4W(T)$.

Suppose $X(t)\le C_\eta t^\eta$ for $t\ge1$, with $1/2<\eta<3/4$. Then for all sufficiently large $T$,

$$
 W(T)\ge c_\eta T^{3-4\eta}.
 \tag{6}
$$

To see this, choose $l=\lfloor\epsilon T^{2-2\eta}\rfloor$ with $\epsilon>0$ sufficiently small so that $|b(T)|\le1/32$. As in Section 3 start the doubling sum at $t_0\in(l/2,l]$, so $b(t_0)$ tends to $1/8$. On the dyadic progression from $t_0$ to $T/2$, sum $X(t)D_l(t)/(2t)$. Summing the two resulting geometric progressions separately gives
$$
 1\le C_\eta\sqrt{W(T)}
 \left[T^{\eta-1/2}/\sqrt l + l^{\eta-1}\sqrt{\log(2T)}\right]+o(1).
$$
The second term in brackets is smaller by a factor $O((l/T)^{\eta-1/2}\sqrt{\log(2T)})=o(1)$, proving (6). The same argument with a fixed sufficiently small prefactor shows that if $W(T)=O(T^\beta)$ with $0<\beta<1$, then $X(t)$ cannot be $o(t^{(3-\beta)/4})$. These are joint restrictions, with no assertion of a power law for either quantity.
