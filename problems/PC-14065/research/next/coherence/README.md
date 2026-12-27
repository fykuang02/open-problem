# PC-14065 · A four-point obstruction to slower full-profile scaling

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Compact bilocal identity](../../yangian/README.md) · [Cut notation](../../cut/README.md) · [Checks](check.py) · [Output](check_output.txt)

## 1. Statement

Use the infinite spin-half XXX chain, nearest-neighbor exchange one and product trace $\omega$. Write $U_t$ for Heisenberg evolution, $\tau_i$ for translation, $J_i=S_i\times S_{i+1}$ for the vector current, and $B_i(t)=\int_0^t U_v J_i\,dv$ for the transfer operator. The two tracial quantities used here are

$$
 V(t)=\omega(B_0^z(t)^2),\qquad
 X(t)^2=\sum_i b_i(t),\quad b_i(t)=\omega(B_0^z(t)B_i^z(t)).
$$

Thus $b_i$ is the zero-field derivative of the rightward transfer across cut $i$ for the sign wall at zero. $X$ is the norm of the total-current primitive in the zero-momentum fiber. The profile change in linear response is $g_i=b_{i-1}-b_i$. The identities and absolute convergence at any finite time follow by the transfer identity, continuity and locality as in [Section 7 of the cut note](../../cut/README.md).

**Two scalar hypotheses.** For some $1/2<\nu<2/3$ suppose that

$$
 X(t)\le C t^\nu,\qquad V(t)\le C t^\nu \qquad(t\ge1).
 \tag{1}
$$

These are implied by a full transfer profile of height and width $O(t^\nu)$ with a discrete absolute envelope whose rescaled sums are uniformly bounded. For the first theorem neither spatial tails nor bounds at nonzero momentum are needed. Testing (1) only on dyadic times suffices, by subadditivity of $X$ and $\sqrt V$ and binary decomposition of real times.

Smooth by the triangular probability $w$ obtained by convolving two copies of the uniform law on $\{0,\ldots,l-1\}$ with integer $l\ge2$, writing $\bar D_i=\sum_a w_a D_{i+a}$. Form the local current and spin product

$$
 Y_i=\bar B_i^y(t),\quad Z_i=\bar S_i^x+\bar S_{i+1}^x,\quad
 F_i=Y_i\circ Z_i,\quad A\circ B=(AB+BA)/2,\qquad
 v_l(t)=\omega(Y_0^2).
$$

These operators are localized up to exponentially small tails outside the propagation cone. For $|x|\ge2l$, the correlation $\omega(F_0F_x)$ is a connected four-point function. All single means and all cross-axis two-point functions vanish by rotations, while $\omega(Z_0 Z_x)=0$ by disjoint support. The four-point function uses the indicated operator ordering. The real signed sum

$$
 C_l(t;d)=\sum_{|x|\ge d}\omega(F_0F_x),\qquad d\ge 2l
$$

is independent of any choice of hydrodynamic profile. It can be computed with a finite propagation buffer at each scale. It does not require choosing a sign for individual summands.

**Theorem.** Put $p=2-2\nu$, $q=2-3\nu>0$ and take $l=\lfloor c_0 T^p\rfloor$, where $c_0>0$ is sufficiently small, for every sufficiently large dyadic $T$. For each $0<\epsilon<q$ there is a dyadic $l<t<T$ at which

$$
 C_l(t;d)\ \ge\ c_\epsilon\,v_l(t)\,t^{q-\epsilon}
 \qquad\text{for every integer}\quad
 2l\le d\le l\,t^{q-\epsilon}.
 \tag{2}
$$

Here $v_l(t)>0$. In fact the proof gives a quantitative lower bound in units of $t^\nu$ instead of $v_l(t)$. Even the **signed** tail must be large, at distances parametrically beyond the spin smoothing length. There is no loss of a volume factor from a direct sum over the full light cone on the right of (2).

**Consequence.** Suppose an independent dynamical estimate on these four-point functions gives

$$
 C_l(t;2l)\le C_\epsilon(1+t/l)^\theta t^\epsilon v_l(t)
 \quad\text{for every }\epsilon>0,
 \qquad 2\le l<t,\quad \theta\ge0 .
 \tag{3}
$$

It suffices to check the dyadic times with constants uniform in both the time and the smoothing length. Using the sum of absolute values is a stronger sufficient test. Under (1) this forces

$$
 \nu\ \ge\ \frac{2+\theta}{3+2\theta}.
 \tag{4}
$$

For $\theta=0$ there can be no common exponent strictly below $2/3$. The same exclusion holds for any smaller exponent by enlarging it slightly into $(1/2,2/3)$. Condition (3) can be obtained, for example, from a pointwise connected correlation bound $C_\epsilon t^\epsilon v_l(t) l^{-1}(1+|x|/[l(1+t/l)^\theta])^{-1-\eta}$ for $|x|\ge2l$ with any fixed $\eta>0$. It is a test of mixed spin and current fluctuations, and is **not proved here for XXX**.

**With a spatial tail bound.** If in addition

$$
 \sum_i |b_i(t)|\le C t^{2\nu}
 \quad\text{or}\quad
 \sum_i |i-1/2|\,|g_i(t)|\le C t^{2\nu},
 \tag{5}
$$

the obstruction (4) improves to

$$
 \nu\ \ge\ \frac{2+\theta/2}{3+\theta}.
 \tag{6}
$$

A stronger version of (2) then holds with $t^{q-\epsilon}$ replaced throughout by $T^{2q-\epsilon}$. The unconditional signed-moment restriction $\nu\ge(3-\sqrt3)/2$ from the companion proof still applies, so one takes the larger of the applicable bounds. The conditions rule out a slower power law. Even at $\theta=0$ they do not determine a coefficient at the borderline exponent.

## 2. Getting a lower bound on a separated four-point tail

Denote by $\|\cdot\|_0$ the zero-fiber norm, the square of which is the sum of all translation covariances for centered operators. Use the compact bilocal density $A_l$ in [the accompanying proof, Eq. (3)](../../yangian/README.md), obtained from the sign kernel minus its smoothing on both legs. Its norm is at most $C\sqrt l$, its overlap with $j=J_0^z$ tends to $1/8$, and its increment $D_l(t)=\|(U_t-1)A_l\|_0$ satisfies $D_l(t)\le Ct/\sqrt l$. The last estimate uses its generator. The exact increment is the difference of two products,

$$
 (U_t-1)A_l=
 \bar B_0^x(t)\circ U_t(\bar S_0^y+\bar S_1^y)
 -(\bar S_0^x+\bar S_1^x)\circ \bar B_0^y(t).
$$

The two products have the same fiber norm. Apply $U_{-t}$ to the first, so the integrated factor becomes $-B^x(-t)$ after smoothing. Spin time reversal flips each spin, preserves the current and reverses the evolution. It maps $B^x(-t)$ to $-B^x(t)$. Exchange the two axes by a rotation, allowing an overall sign. Each transformation preserves the fiber norm, including the antiunitary transformation at momentum zero. Consequently

$$
 D_l(t)^2\le4\|F_0\|_0^2.
 \tag{7}
$$

For clarity, the following estimate only bounds the **near** part and needs no decorrelation assumption. For $N=l+t$, $t\ge1$, the weighted independent-spin law of $Z_i$ gives $\omega(1_{|Z_i|>b})\le 2\exp(-c l b^2)$. Take $b=C_*\sqrt{\log(2N)/l}$ with $C_*$ sufficiently large. Split the product $Y_i Z_i$ by the spectral projection of $Z_i$. Its tracial norm is at most $b\|Y_i\|_2+C t N^{-10}$ since $\|Y_i\|_\infty\le Ct$ and $\|Z_i\|_\infty\le1$. The reverse order is the adjoint. Thus for $2l\le d\le N^3$, by Cauchy–Schwarz,

$$
 \frac{D_l(t)^2}{4}
 \le C_l(t;d)+ C\frac{d}{l}\log(2N)\,v_l(t)+C N^{-12}.
 \tag{8}
$$

Only two estimates on the smoothed transfer are needed. Jensen gives $v_l(t)\le V(t)\le Ct^\nu$. For $1\le t\le l$ we have

$$
 v_l(t)\le C t^{2\nu}/l.
 \tag{9}
$$

Indeed in the common anchored Pauli basis the generator $L_k$ of a momentum fiber differs from $L_0$ by at most $3|k|$, as proved in the companion note. Duhamel bounds the primitive's norm at $k$ by $X(t)+3|k|\int_0^t X(u)\,du$. Integrating its square with weight $|\widehat w(k)|^2\,dk/(2\pi)$ gives $C t^{2\nu}(1+t^2/l^2)/l$, using $\|\nabla w\|_2\le2l^{-3/2}$. This proves (9) without a hypothesis on any nonzero momentum. Under (5), (9) holds at **all** times $t\ge1$. Indeed the first alternative of (5) follows from the second by summing the differences $g_i$ from the nearer infinity on each side, with at most $2|i-1/2|$ multiplicity. The tracial norm squared of the smoothed transfer is the pairing of $b_i$ with the autocorrelation of $w$, bounded pointwise by $1/l$.

For $t\le l$ the known finite-range estimate gives $D_l(t)\le C t^\nu\sqrt{\log(2l)/l}$ for $1\le t\le l$. Explicitly the two products in (7) have effective support of length $O(l)$ by finite-range propagation. Cutting at a sufficiently large multiple of $l$ gives exponentially small operator error, and telescoping larger cutoffs gives exponentially small fiber error since an interval of length $n$ costs at most $\sqrt{2n}$ in passing from tracial to fiber norm. Use the near-product norm bound and (9). The localization details are in [the cut proof, Section 3](../../cut/README.md).

## 3. Selection of a witness

Write $b(t)=(B_0^z(t),A_l)_0/t$. The exact integrated-current cocycle and unitarity give $|b(2t)-b(t)|\le X(t)D_l(t)/(2t)$. This is paired with the full current, without assuming positivity of its spatial covariance. At the terminal time,

$$
 |b(T)|\le C\sqrt l\,T^{\nu-1}\le C\sqrt{c_0}.
$$

Choose $c_0$ to make this less than $1/32$. At zero time the limit tends to $1/8$ as $l$ grows. Dyadic times below one cost $O(1/\sqrt l)$ in total because $X(t)\le Ct$. Those from one through $l$ cost
$O(\sqrt{\log(2l)}\,l^{2\nu-3/2})=o(1)$ by (9) and the preceding estimate on $D_l$. Hence

$$
 c\le\sum_{l<t<T,\ t\text{ dyadic}} t^{\nu-1}D_l(t).
$$

There are at most $C\log(2T)$ summands. Some dyadic $l<t<T$ must have

$$
 D_l(t)^2\ge c\,t^{2-2\nu}/\log^2(2T).
 \tag{10}
$$

Here $\log(2t)$ and $\log(2T)$ are comparable. Since $v_l(t)\le C t^\nu$, (10) dominates $v_l(t)t^q/\log^2(2T)$. Insert this in (8) for every $d\le l t^{q-\epsilon}$. The second term on the right of (8) is $o(t^{2-2\nu}/\log^2(2T))$, uniformly over these distances. We obtain the stronger lower bound $C_l(t;d)\ge c' t^{2-2\nu}/\log^2(2T)$, proving (2). The positivity of $v_l(t)$ follows since otherwise $F_0$ vanishes in trace norm and so does the increment by (7). The factor $(1+t/l)^\theta$ in (3) is at most $C t^{(2\nu-1)\theta}$ as $l\ge c T^p\ge c t^p$. Letting $\epsilon$ tend to zero gives $2-3\nu\le(2\nu-1)\theta$, which is (4).

Under (5), using (9) also for $t>l$ improves the ratio of the bound (10) to $v_l(t)$ to at least

$$
 \frac{c\,l\,t^{2-4\nu}}{\log^2(2T)}
 \ge \frac{c'\,T^{4-6\nu}}{\log^2(2T)} .
$$

The same absorption in (8) works up to $d\le lT^{2q-\epsilon}$, giving the stated strengthening. These cutoffs satisfy $d\le N^3$ since $T\le C l^{1/p}$ and $2q<p$ for $\nu>1/2$. Combining with $(1+t/l)^\theta\le C T^{(2\nu-1)\theta}$ gives $4-6\nu\le(2\nu-1)\theta$, which proves (6).

## 4. Interpretation and limitations

The coherent sum in (2) cannot be explained by a disconnected product of two-point functions because each summand is beyond the overlap of the two spin windows. This makes (3) a separate, order-sensitive four-point test accessible from the microscopic dynamics. It is only a sufficient test for an exponent restriction. Its failure would not establish a slow profile. Even when it holds, a power-law obstruction alone does not prove existence of a scaling profile, KPZ statistics, or an absolute-transfer amplitude.
