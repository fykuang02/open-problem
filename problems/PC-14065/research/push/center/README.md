# A one-bond angular area test for the sharp XXX wall

This argument for [PC-14065](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) starts with the ordered bilocal charge and doubling method in [Hexagon 2612.04305v1](https://hexagonmath.org/pdf/2612.04305v1). An interval identity below cancels the two-boundary time-ordered cross terms. This reduces one obstruction to a **single-bond** test, without summing distant four-point correlations. The single-bond bound is an open dynamical hypothesis.

Use exchange one and normalized infinite-temperature product trace $\omega$. Write $S_i=\sigma_i/2$, $U_v$ for Heisenberg evolution, $J_i=S_i\times S_{i+1}$ and $B_i(t)=\int_0^t U_v J_i\,dv$. In every vector product below use the Jordan convention $(E\times F)^a=\sum_{bc}\varepsilon_{abc}(E^b F^c+F^c E^b)/2$. In particular $E\times F=-F\times E$. Define the local angular integral

$$
 A_i(t)=\int_0^t \left[(U_vJ_i)\times B_i(v)+\tfrac12 U_v(S_i+S_{i+1})\right]dv .
 \tag{1}
$$

Only one physical bond and its two endpoint spins occur in this definition. Write $\|\cdot\|_2$ for the tracial norm. For the linear transfer $b_j(t)=\omega(B_0^z(t)B_j^z(t))$ put $R(t)=(\sum_j|b_j(t)|)^{1/2}$, $V(t)=b_0(t)$. These are finite by locality.

**Claim.** Assume $R(t)\le C t^\nu$ for $t\ge1$ with $1/2<\nu<2/3$. Then on an unbounded sequence of dyadic times,

$$
 \|A_0^z(t)\|_2\ \ge\ c\,t^{2-2\nu}/\log(2t).
 \tag{2}
$$

In particular an estimate $\|A_0^z(t)\|_2\le C_\epsilon t^{2/3+\epsilon}$ for every $\epsilon>0$ precludes any such smaller full-profile exponent. A bound on the **combined** integral is enough. No claim of a KPZ limit follows.

## Exact cancellation

For $I=(a,b]\cap\mathbb Z$, let $S_I=\sum_{i\in I}S_i$ and $Q_I=\sum_{r<s,\ r,s\in I} S_r\times S_s$. Then

$$
 (U_t-1)Q_I=
 (B_a(t)+B_b(t))\times\frac{S_I+U_t S_I}{2}
 + A_a(t)-A_b(t).
 \tag{3}
$$

Indeed $\dot S_i=J_{i-1}-J_i$ at time zero gives
$$
 \dot Q_I=(J_a+J_b)\times S_I-
 \sum_{r\in I}(J_{r-1}+J_r)\times S_r .
$$
By the spin-half anticommutator $J_{r-1}\times S_r=-S_{r-1}/2$ and $J_r\times S_r=S_{r+1}/2$. The remaining sum with its minus sign is $(S_a+S_{a+1}-S_b-S_{b+1})/2$. Evolve and integrate. Using $U_vS_I=S_I+B_a(v)-B_b(v)$, the mixed terms $(U_vJ_b)\times B_a(v)-(U_vJ_a)\times B_b(v)$ are the derivative of $B_b(v)\times B_a(v)$. This gives precisely the endpoint average in (3).

## A probe away from both ends

Take $I=(0,L]$ and let $f_i=f(i/L)$ for a fixed nonnegative smooth nonzero $f$ supported in $(1/3,2/3)$. Put $P(t)=\sum_i f_i B_i^z(t)$, $Q=Q_I^z$. For the ordinary tracial pairing define $d(t)=(P(t),Q)/(tL)$. By Pauli orthogonality $\|Q\|_2\le C L$, and
$$
 d(0+)=\sum_i f_i/(8L)\longrightarrow \tfrac18\int f>0,\qquad
 \|P(t)\|_2^2\le C L R(t)^2.
$$
The latter uses the covariance expression and $\sum_i f_i f_{i+j}\le C L$. Also $V(t)\le C R(t)$ because
$0\le V(t)-b_j(t)\le |j|/2$ by continuity and the variance of a block spin at both endpoints. Sum this triangular bound when $V\ge1$ and use $R^2\ge V$ otherwise.

For $0<t\le c_*L$ with sufficiently small fixed $c_*>0$, locality gives $|d(t)-d(0+)|\le C e^{-cL}$. To see this, move the evolution of the probe to $Q$. Its derivative is the two boundary terms displayed above. Approximate each evolved boundary factor by its trace conditional expectation within radius $L/16$ of its original support and each evolved individual spin in $S_I$ similarly. The [Lieb–Robinson estimate](https://arxiv.org/abs/1004.2086) makes all errors exponentially small even after summation and time integration. Each product pairs to zero with a probe bond: its spin factor cannot intersect both the boundary factor and the probe, and each isolated factor has zero mean. The single endpoint terms vanish likewise.

At $1\le t\le T$ equation (3) gives

$$
 \|(U_t-1)Q\|_2\le
 2\|A_0^z(t)\|_2+C\sqrt{L V(t)\log(2T)}+C T^{-4}
 \tag{4}
$$

for $L\le T$. For each component of $S_I$ at time zero or $t$, the tracial distribution is a sum of independent signs divided by two. Truncate this factor at $C_*\sqrt{L\log(2T)}$. Its remaining spectral tail has trace $\le C T^{-16}$ by the subgaussian bound with large $C_*$. Apply the bounded part to the tracial norm of each $B_i^a(t)$, which equals $\sqrt{V(t)}$ by rotation. On the tail use $\|B_i^a(t)\|_\infty\le Ct$ and $\|S_I^a\|_\infty\le L/2$. Both product orders give the same norm.

## Selecting a witness

Take $T$ dyadic and $L=\lfloor c_0 T^{2-2\nu}\rfloor$ with a sufficiently small fixed $c_0>0$. Then $|d(T)|\le C\sqrt L T^{\nu-1}$ is less than half the limiting static overlap. From the integrated-current cocycle

$$
 |d(2t)-d(t)|\le\frac{\|P(t)\|_2\|(U_t-1)Q\|_2}{2tL}.
$$

Sum from the last dyadic $t\le c_*L$ through $T/2$. In this sum the endpoint contribution of (4) is bounded by $C\sqrt{\log(2T)}\sum_{t\ {\rm dyadic},\ t\ge c_*L/2} t^{3\nu/2-1}=o(1)$. The exponent is negative. Thus
$$
 c\le\sum_{c_*L/2\le t<T,\ t\ {\rm dyadic}}
 \frac{t^{\nu-1}}{\sqrt L}\|A_0^z(t)\|_2 .
$$
One summand is at least $c'/\log(2T)$. Since $\sqrt L\ge c T^{1-\nu}\ge c t^{1-\nu}$ and $\log T=O(\log t)$ throughout this range, this proves (2). The area test concerns time-ordered correlations at a single physical bond. It does not postulate a shape or a pointwise sign for spin correlations.
