# A bound at all times for the four-point obstruction

[Problem PC-14065](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Interval identity](center/README.md) · [Earlier two-scale proof](../next/total/README.md) · [Exponent checks](check.py)

This is a local research draft. The starting points are the ordered charge and time doubling of [Tanaka, Hexagon 2612.04305v1](https://hexagonmath.org/pdf/2612.04305v1) and our [exact two-endpoint cancellation](center/README.md). The key improvement is to retain two different bounds on the same interval increment **inside** the time summation.

## 1. Result and meaning of width

For the exchange-one spin-half XXX chain at infinite temperature, use the tracial state $\omega$, the component spins $S_i^a=\sigma_i^a/2$, the vector current $J_i=S_i\times S_{i+1}$, and $B_i(t)=\int_0^t U_s J_i\,ds$. A cross product of operators uses the symmetrized product in each entry. Norms without a fiber index are normalized tracial Schatten norms. Write $[B]^r_i=r^{-1}\sum_{j=0}^{r-1}B_{i+j}$. Define

$$
 W(t)=\sup_{r\in\mathbb N}\sqrt r\,\|[B^z]^r_0(t)\|_2,\qquad
 R(t)^2=\sum_{j\in\mathbb Z}|b_j(t)|,\qquad b_j(t)=\omega(B_0^z(t)B_j^z(t)).
$$

These quantities are finite at each finite time by locality. Direct summation gives

$$
 X(t)^2=\sum_j b_j(t)\le W(t)^2=
 \sup_r\sum_{|j|<r}(1-|j|/r)b_j(t)\le R(t)^2 .
$$

The first inequality uses the limit as $r\to\infty$. The response $b_j$ is the zero-bias transfer across cut $j$ for the sharp wall at zero. The relation to the signed spin second moment and the bias convention are detailed [here](../cut/README.md).

**Theorem.** For every $\nu<\nu_*=(19-\sqrt{73})/16=0.6534997659\ldots$,

$$
 \limsup_{t\to\infty}t^{-\nu} W(t)=\infty. \tag{1}
$$

In particular, a common power-law upper bound on the height and width of the *full transfer profile*, with integrable absolute tails at that scale, requires an exponent at least $\nu_*$. The same applies to an upper bound on $R$ alone. This is an unconditional exclusion of slower upper envelopes. It is not a pointwise lower bound on $X$, on $b_0$, or on every time window. For $X$ alone the [previous exponent](../next/total/README.md) is still the one proved here.

Assume to the contrary $W(t)\le Ct^\nu$ for $t\ge1$. We may enlarge $\nu$ to lie in $(0.63,\nu_*)$. All component bounds hold by isotropy. In particular
$\|[B^a]^r_i(t)\|_2\le Ct^\nu/\sqrt r$. No sign restriction on $b_j$ or four-point mixing assumption is imposed.

## 2. The single-cut fourth moment

In fact for each time $t\ge1$ with $M=1+W(t)$,

$$
 \|B^a_i(t)\|_4^2\le C M\log(e+t^2/M).                           \tag{2}
$$

For $p\ge2$, spin continuity and the subgaussian distribution of a segment spin at either endpoint give
$\|B_i^a-B_{i+j}^a\|_p\le C\sqrt{pj}$. Consequently $D=B_i^a-[B^a]^r_i$ has tail
$\omega(1_{|D|>u/2})\le C\exp(-cu^2/r)$ by optimizing Markov's inequality over $p$. No common classical distribution at the two times is used. The singular-value counting inequality for the sum of two matrices bounds the tail at $u$ by the sum of their tails at $u/2$. Indeed on the intersection of the two good spectral subspaces the norm of the sum on each vector is at most $u$ times its norm. The trace of the complementary projection is at most the sum of the bad traces. This proof works in the tracial von Neumann algebra as well. Thus

$$
 \omega(1_{|B_i^a|>u})\le C e^{-cu^2/r} + 4W(t)^2/(ru^2).
$$

For $u\ge C_0\sqrt M$ take $r=\lfloor u^2/(K\log(e+u^2/M))\rfloor$, first fixing $K$ sufficiently large, then $C_0$. The right side is bounded by $C M^2 u^{-4}\log(e+u^2/M)$. Integrate against $4u^3\,du$ up to $\|B_i^a(t)\|_\infty\le Ct$, using probability one below the threshold. This gives (2). The same argument with $r=\lceil M\rceil$ at $p=2$ directly yields $\|B_i^a\|_2^2\le CM$.

## 3. A spatial average of the angular integral

Define $A_i$ as in [the interval identity](center/README.md),

$$
 A_i(t)=\int_0^t \big[(U_sJ_i)\times B_i(s)+U_s(S_i+S_{i+1})/2\big]\,ds .
$$

Time doubling gives

$$
 A_i(2s)=A_i(s)+U_s A_i(s)+K_i(s),\qquad K_i(s)=(U_s B_i(s))\times B_i(s).
$$

For $s\ge1$, (2) and Hölder imply $\|K_i^z(s)\|_2\le C s^\nu\log(2s)$. Rotations center this operator. Its correlations are exponentially small beyond distance $C_*s$ by the [Lieb–Robinson estimate](https://arxiv.org/abs/1004.2086). Indeed localizing each current integral from times in $[0,2s]$ to radius $|x|/3$ and then multiplying costs at most $C(1+s)^2e^{2vs-c|x|/3}$ in operator norm. For the covariance the additional factor is at most $C(1+s)^2$. The localized products at separation $|x|$ factor by the product trace and one may use rotation-covariant trace projections. The sum of this tail is bounded uniformly for $C_*$ sufficiently large. At smaller distances use Cauchy–Schwarz. It follows that

$$
 \|[K^z]^L_i(s)\|_2\le C\min(1,\sqrt{s/L})s^\nu\log(2s). \tag{3}
$$

At $1\le s<2$ the same localization argument on $A$ gives $\|[A^z]^L_i(s)\|_2\le C/\sqrt L$. Iterate doubling up to $t$ from $s_0\in[1,2)$ with $t=2^n s_0$. Translation commutes with evolution. For $t\ge1$,

$$
 \begin{aligned}
 \|[A^z]^L_i(t)\|_2
 &\le C t/\sqrt L+C\sum_{s=2^j s_0,\ 0\le j<n}
 (t/s)\min(1,\sqrt{s/L})s^\nu\log(2s)\\
 &\le C t L^{\nu-1}\log(2L).                                    \tag{4}
 \end{aligned}
$$

The two geometric sums on either side of $L$ converge because $1/2<\nu<1$. The estimate applies also when $t<L$.

## 4. Two estimates on the same charge change

Let $Q_I=\sum_{i<j,\ i,j\in I} S_i\times S_j$ and average on the two independent ends,

$$
 Q=\frac{1}{L^2}\sum_{a=-L+1}^{0}\sum_{b=L}^{2L-1} Q_{(a,b]}^z .
$$

Write $\Delta_t=U_t-1$. By the [exact identity (3)](center/README.md) the area part of $\Delta_t Q$ is a difference of two length-$L$ averages. For $1\le t$ and $t^\nu\le L$, (4) gives

$$
 \|\Delta_t Q\|_2\le C\big(t L^{\nu-1}\log(2L)+\sqrt{L t^\nu}\sqrt{\log(2t)}\big).   \tag{5}
$$

For the endpoint products in that identity use Hölder with (2) and the fourth norm $O(\sqrt L)$ of a spin sum at either endpoint. The contact term in $A$ must be kept in the doubling. It is included in (4).

Independently, for an integer $1\le u\le L$, replace both spins in $Q_I$ by their forward $u$-site averages. Denote this charge by $Q_I^{(u)}$. Its difference from $Q_I$ at either common time has second norm at most $C\sqrt{Lu}$. In the two-spin coefficient array only a strip of width $O(u)$ around the diagonal and the two ends changes. The coefficients are bounded, the coincident-site Jordan cross products vanish, and Pauli words on distinct pairs are orthogonal. For $I=(a,b]$ use a bar for this averaging. Telescoping continuity gives exactly

$$
 \Delta_t Q_I^{(u)}
 =\sum_{j\in I}(\bar B_a(t)-\bar B_{j-1}(t))\times U_t\bar S_j
 +\sum_{i\in I}\bar S_i\times(\bar B_i(t)-\bar B_b(t)).
$$

For $L\le C_1 t$ the tracial second norm of each product is bounded by $C(t^\nu/\sqrt u)\sqrt{\log(2t)/u}$. Truncate the spectral distribution of the spin packet at $K\sqrt{\log(2t)/u}$ and use the variance bound on the transfer. The tail has trace at most $C(2t)^{-10}$ for sufficiently large $K$, and the transfer operator norm is at most $Ct$. This controls both product orders. For $t^\nu\le L\le C_1 t$, taking $u$ comparable to $(L t^{2\nu})^{1/3}$ gives

$$
 \|\Delta_t Q\|_2\le C\big(\sqrt{Lu}+(L/u)t^\nu\sqrt{\log(2t)}\big)
 \le C L^{2/3} t^{\nu/3}\sqrt{\log(2t)}.                     \tag{6}
$$

For every fixed $C_1$ these inequalities have constants independent of $L,t$. Squaring the better of (5) and (6) bounds a long-time four-spin expression, namely $\omega((\Delta_t Q)^2)$. It is distinct from a bound for the entire zero-momentum four-point sum in [condition (E)](../next/endpoint.md).

## 5. Time doubling and the crossing exponent

Take the central probe $P(t)=\sum_{i=\lceil L/3\rceil}^{\lfloor 2L/3\rfloor} B_i^z(t)$, and
$d(t)=(P(t),Q)/(Lt)$ in the tracial inner product. The probe is a single box, so its norm is at most $C\sqrt L\,t^\nu$ for $t\ge1$. Also $\|Q\|_2\le C L$ and $d(0+)\to1/24$. For $0<t\le c_*L$, $d(t)=d(0+)+O(e^{-cL})$, uniformly in the endpoints. This follows from the boundary derivative and disjoint support proof in [the probe argument](center/README.md). The sharp box weights introduce no derivatives. The integrated-current cocycle gives

$$
 |d(2t)-d(t)|\le C t^{\nu-1}\|\Delta_t Q\|_2/\sqrt L .
$$

Take $T$ dyadic and $L=\lfloor c_0 T^{2-2\nu}\rfloor$. Then $|d(T)|\le C\sqrt L\,T^{\nu-1}$ is small for sufficiently small fixed $c_0$. Also $T^\nu\le L$ eventually since $\nu<2/3$. Sum the last display from the last dyadic time $t\le c_* L$ up to $T/2$. Equations (5) and (6) imply

$$
 c\le C\log(2T)\sum_{\substack{c_*L/2\le t<T\\ t\ {\rm dyadic}}}
 \left[t^{3\nu/2-1}+
 \min\{t^\nu L^{\nu-3/2},\ L^{1/6}t^{4\nu/3-1}\}\right].        \tag{7}
$$

The sum of the first terms decays as a power of $L$. Inside the minimum, the first term increases in $t$ and the second decreases. They are equal at $t=L^{1/\lambda}$ with $\lambda=(3-\nu)/(5-3\nu)$. Even extending the dyadic sum of their minimum to **all** positive scales, it is bounded by a constant times

$$
 L^{1/6+(4\nu/3-1)/\lambda}
 = L^{-(8\nu^2-19\nu+9)/(2(3-\nu))}.
$$

This tends to zero at a power rate for $\nu<\nu_*$, a contradiction. This proves (1). Optimizing an isolated single-bond bound before doing the sum would lose the dependence on $L$.

## 6. Where the remaining power is lost

Here is a sufficient test at just two consecutive time intervals. Suppose, whenever the putative slower envelope holds, one can prove for dyadic $s\ge1$ and each $\epsilon>0$ that

$$
 \sum_x\big|\omega(K_0^z(s) K_x^z(s))\big|
 \le C_\epsilon s^{3\nu+\epsilon}.                             \tag{8}
$$

It suffices to assume the corresponding upper bound on the triangularly weighted sum without absolute values, uniformly in its length $L$. This is a four-transfer correlation, with one transfer on $[0,s]$ and one on $[s,2s]$ at each cut. The fourth-moment bound (2) with finite propagation currently gives $C s^{2\nu+1}\log^2(2s)$. The missing improvement concerns the distance over which the products add coherently.

Indeed (8) replaces (3) by $C_\epsilon s^{(3\nu+\epsilon)/2}/\sqrt L$. Choose $\epsilon<2-3\nu$. Summing the doubling expansion now gives $Ct/\sqrt L$ in (4) on dyadic times, since the ratio of the geometric sum is strictly less than one. In (7) the minimum may be replaced by $t^\nu/L$. Its sum is bounded by $CT^\nu/L=O(T^{3\nu-2})$. This rules out every slower power and would prove the $2/3$ exclusion. In fact any exponent strictly below 2 on the right of (8) suffices, and $2+o(1)$ also works by choosing a small power slack before summing.

No estimate of type (8) is asserted for the microscopic chain. In particular a general operator-density counterexample to a different four-point test does not establish or disprove (8).

### The disconnected contribution already has the required order for a full profile

For this last paragraph assume the original envelope $R(s)\le Cs^\nu$. Let $D_i=B_i(s)$ and $E_i=U_s B_i(s)$. For any fixed component the translation spectra of $D$ and $E$ coincide and equal $g(k)=\sum_x b_x(s)e^{-ikx}\ge0$. A mixed spectrum has modulus at most $g(k)$ by positivity of the $2\times2$ spectral matrix. Consequently for $P,Q\in\{D,E\}$,

$$
 \sum_x|\omega(P_0^a Q_x^a)|^2
 \le\int_{-\pi}^\pi g(k)^2\,\frac{dk}{2\pi}
 \le R(s)^2 b_0(s)\le C s^{3\nu}.                         \tag{9}
$$

The last inequality uses the variance estimate after (2). Different components have zero covariance by rotations. Expand the two Jordan cross products in (8). In each ordered four-factor trace subtract the three products of two-point traces, keeping the original order in each pair. Pairings internal to a cut vanish by the different axes. Every remaining disconnected product has absolute spatial sum at most $C s^{3\nu}$ by (9) and Cauchy–Schwarz. Thus for the full profile only the **connected** contribution needs a new bound, and a one-sided bound on its triangular sum of order $s^{2+o(1)}$ suffices. No assumption of Wick factorization was used to estimate the pairings.

## 7. Quantitative bound in each power window

One can keep the endpoint power with a small logarithmic denominator. Put
$$
 h=\nu_*,\qquad w=\frac{3-4h}{3-h},\qquad
 \beta=\frac{1+5w}{8+4w}=0.21049929775\ldots .
$$
For every sufficiently large dyadic $T$ there is a dyadic $t\in[T^{1/5},T]$ with
$$
 W(t)\ge c\,t^h(\log t)^{-\beta}.                            \tag{10}
$$

To see this suppose the reverse strict inequality holds throughout the window with constant $\eta$ replacing $c$. Write $H=\log T$ and take $L=\lfloor c_0 T^{2-2h}\rfloor$ as before. At each dyadic time in the window $1+W(t)\le C\eta t^h H^{-\beta}$ for sufficiently large $T$ depending on $\eta$. At earlier times use $W(s)\le C s$ by Minkowski and orthogonality of the instantaneous currents. In (4) the contribution of $s<T^{1/5}$, including the base, is $O(t L^{-1/2} T^{1/10} H)$, absorbed into $C\eta t L^{h-1}H^{1-\beta}$ since $(2-2h)(2h-1)>1/5$. This latter expression therefore bounds the entire averaged integral on the dyadic times used in (7).

In (6) choose $u$ comparable to $(L\eta^2 t^{2h} H^{1-2\beta})^{1/3}$, within $[1,L]$ throughout since $h<2/3$. The endpoint term of (5) still gives a power-decaying sum. The two remaining terms in the minimum of (7), now including their full prefactors, are bounded by constants times

$$
 a(t)=\eta^2 t^h L^{h-3/2} H^{1-2\beta},\qquad
 b(t)=\eta^{4/3} L^{1/6} t^{4h/3-1} H^{1/6-4\beta/3}.
$$

The sum of the minimum is at most a constant times the common value at the positive real crossing of these two powers, by two geometric series. This value equals $a(t)^w b(t)^{1-w}$ at any $t$. All powers of $t,L,H$ cancel by the definitions of $w,h,\beta$. Hence the right side of the doubling inequality is $O(\eta^{(4+2w)/3})+o(1)$, impossible for small fixed $\eta$. This proves (10). The same proof works with $1/5$ replaced by $0.21$, so rounding the upper end of an arbitrary large real window down to a power of two gives the assertion with $1/5$ for real $T$ as well.

### Consequence for the positive second moment of the spin propagator

Let $p_x(t)=\chi^{-1}\omega(S_0^z U_t S_x^z)$. Then $p$ is even and sums to one. Continuity and the endpoint variance of a density difference give
$2b_j-b_{j+1}-b_{j-1}=2\chi(\delta_{j0}-p_j)$. By decay at infinity the unique solution is
$$
 b_j(t)=\chi\sum_x p_x(t)(|x|-|j|)_+ .
$$
Indeed the discrete second difference of $|j|$ is twice the Kronecker delta and the reflected pair of shifts gives the displayed kernel. Since $\sum_j (|x|-|j|)_+=x^2$, positivity of the box weights gives
$$
 W(t)^2\le \chi\sum_x x^2\max\{p_x(t),0\}.
$$
Thus (10) proves an unconditional positive second moment of order **at least** $c\,t^{(19-\sqrt{73})/8}/(\log t)^{2\beta}$ along the witnesses. It allows sign changes of $p_x$. This form compares to the positive-moment observable in [Tanaka](https://hexagonmath.org/pdf/2612.04305v1), with the time unit adjusted for the exchange convention. It does not promote the bound to the signed moment.
