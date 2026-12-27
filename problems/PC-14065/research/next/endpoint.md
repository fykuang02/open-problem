# A conditional lower bound at the power 2/3 without a logarithm

[Compact Yangian identity](../yangian/README.md) · [Four-point obstruction](coherence/README.md) · [Lower bounds without decorrelation](total/README.md) · [Wall and moment identities](../cut/README.md)

The obstruction to exponents below $2/3$ alone would permit a width $t^{2/3}/\log t$, or dips at isolated late times. Here is a condition giving the actual lower order $c t^{2/3}$ at **each sufficiently large real time**. The four-point input remains unproved for the XXX chain.

## 1. A scale inequality without any assumed growth power

Use the notation of the linked notes. At infinite temperature let $B_i^a(t)$ be the time integral of the current on a physical bond, $X(t)=\|B_0^z(t)\|_{k=0}$ its zero-momentum norm, $b_i(t)=\omega(B_i^z(t) B_0^z(t))$ and $V(t)=b_0(t)$. Put

$$
 R(t)=\left(\sum_i |b_i(t)|\right)^{1/2},\qquad X(t)^2=\sum_i b_i(t)\le R(t)^2.
$$

With the triangular weights $w$ of length $2l-1$ from the companion note, put $\bar D_i=\sum_a w_a D_{i+a}$,
$Y_i=\bar B_i^y(t)$, $Z_i=\bar S_i^x+\bar S_{i+1}^x$ and $F_i=(Y_i Z_i+Z_i Y_i)/2$. These operators use only the microscopic chain. Write $v_l(t)=\omega(Y_0^2)$. Consider the following dimensionless hypothesis at $t\ge1$, $l\ge2$:

$$
 \sum_{x\in\mathbb Z}\omega(F_0 F_x)\le C_F v_l(t).
 \tag{E}
$$

Here and below $l$ is an integer. For a sufficient pair of tests one can take

$$
 \omega(Y_0^4)\le C v_l(t)^2,\qquad
 \sum_{|x|\ge2l}\omega(F_0 F_x)\le C v_l(t).
 \tag{E'}
$$

Indeed $\omega(Z_0^4)\le C/l^2$ by the independent spin distribution at time zero. Tracial Hölder then gives $\|F_0\|_2^2\le C v_l(t)/l$. Sum Cauchy–Schwarz over fewer than $4l$ nearby translations and add the second estimate. A bound on the **signed** long-range sum suffices. Spatial independence of the initial spins alone does not control this sum because the integrated currents have evolved. In (E) no width, limiting shape or amplitude occurs.

Under (E), for every $T\ge2$ one has the scale inequality

$$
 \boxed{\quad X(T)\left(1+\sum_{j\ge1:\,t_j\ge1}
       \frac{X(t_j) R(t_j)}{t_j}\right)\ge c T,\qquad t_j=T/2^j .\quad}
 \tag{1}
$$

The constant is independent of $T$. There is no premise of regular variation in (1).

**Proof.** The compact bilocal $A_l$ has $\|A_l\|_{k=0}\le C\sqrt l$ and $(J_0^z,A_l)_{k=0}\to1/8$. Its increment norm $D_l(t)$ is at most twice the zero-momentum norm of $F_0$, by the exact identity (3) in the Yangian note, time reversal and rotation as detailed in the [four-point proof](coherence/README.md). The tracial two-point norm obeys

$$
 v_l(t)=\sum_r b_r(t)\sum_a w_a w_{a+r}\le R(t)^2/l.
$$

Consequently $D_l(t)\le 2\sqrt{C_F} R(t)/\sqrt l$. For $0<t<1$ use $D_l(t)\le Ct/\sqrt l$ from the generator. Telescope $(B_0^z(t),A_l)_{k=0}/t$ over the successive halvings of **the actual time $T$** down to zero. Each difference is bounded by $X(t_j)D_l(t_j)/(2t_j)$ and $X(t)\le Ct$ for $t<1$. Thus, for all $l\ge l_0$,

$$
 c_0\le C_1 \sqrt l\,X(T)/T+C_2 S(T)/\sqrt l,\qquad
 S(T)=1+\sum_{j:\,t_j\ge1}\frac{X(t_j)R(t_j)}{t_j}.
$$

Take the smallest integer $l\ge l_0$ with $\sqrt l\ge 2C_2 S(T)/c_0$. Then $\sqrt l\le C S(T)$, proving (1). No step requires $T$ to be dyadic.

## 2. Three consequences with distinct premises

1. If the **upper** envelope $R(t)\le Ct^{2/3}$ holds for $t\ge1$, summing $t_j^{1/3}$ gives $S(T)\le C' T^{1/3}$, hence
$$
 c T^{2/3}\le X(T)\le R(T)\le C T^{2/3}.
 \tag{2}
$$
   Even without the upper envelope, $R(t)=o(t^{2/3})$ is impossible under (E), since it would imply $S(T)=o(T^{1/3})$. If a width $r$ of the linear wall obeys $\sum_i |i-1/2|\,|g_i(t)|\le C r(t)^2$, then $R(t)\le C' r(t)$ by telescoping $g_i=b_{i-1}-b_i$ on each half-line. The same conclusions excluding a smaller scale apply to this width.

2. There is an alternative with **no assumed value for an upper exponent**. Suppose for some $\alpha>1/2$ the width has bounded earlier values relative to its current scale in the sense
$$
 R(t_j)\le C(t_j/T)^\alpha R(T)\quad (t_j\ge1).
 \tag{3}
$$
   This holds, for example, when $R(t)$ itself has two-sided bounds by constant multiples of the same power of $t$ with exponent above $1/2$. Then $S(T)\le 1+C' R(T)^2/T$ by the positive power $2\alpha-1$. Since $X(T)\le R(T)$, (1) gives
$$
 R(T)+C'R(T)^3/T\ge cT,
 \qquad R(T)\ge c' T^{2/3}.
 \tag{4}
$$
   The same conclusion holds for the single cut $V(T)$ if the absolute sum also obeys $R(T)\le C V(T)$. This last condition tests whether the total area of the transfer profile is at most a constant times its central height squared.

3. For an order bound on the actual cut, take the premise of item 1 and assume uniform control of the distant transfer,
$$
 \lim_{M\to\infty}\limsup_{T\to\infty}T^{-4/3}
   \sum_{|i|>M T^{2/3}} |b_i(T)|=0.
 \tag{5}
$$
   By (2) and (5), the inner interval must carry signed area at least $c T^{4/3}$ at each sufficiently large $T$, for some fixed $M$. Since $|b_i|\le V$, this gives $V(T)\ge c' T^{2/3}$. Conversely
$$
 0\le V(t)-b_i(t)=\tfrac12\|B_i^z(t)-B_0^z(t)\|_2^2
 \le 2\chi |i|,\qquad \chi=1/4
$$
   by conservation and the product trace of a spin sum at a single time. Summing the resulting triangular lower bound near the origin gives $V(t)\le C R(t)$ (for $V<1$ use $R^2\ge V$). Thus $V(T)\asymp T^{2/3}$. The endpoint tilt estimate in [the single-cut note, (15)](../cut/README.md) then implies $B_0(h,T)/h\ge c_K T^{2/3}$ for $|h|\sqrt T\le K$. It even holds at every $|j|\le c'_K T^{2/3}$ by (17). This conclusion uses all premises of this item and (E).

Equation (E) would be substantially stronger than what follows from the light cone when $t/l$ grows. A positive result on a fixed small ring cannot validate it at unbounded times and lengths. None of these arguments singles out the stationary KPZ shape.
