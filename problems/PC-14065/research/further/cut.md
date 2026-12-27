# The physical bond, with no assumed full-profile exponent

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Definitions and the averaged probe](bound.md) · [Angular integral identity](../push/center/README.md) · [Local spectral computation](local/README.md)

The estimates in this note refer to the **single fixed bond** at the initial wall, not to a favorable wavelength. Use $H=\sum S_i\cdot S_{i+1}$, $S=\sigma/2$, $\omega$ the product trace and $U_t$ the infinite-volume Heisenberg dynamics. Let $j=J_0^z$, $J_i=S_i\times S_{i+1}$ and $B_i(t)=\int_0^t U_v J_i\,dv$. Define
$$
 V(t)=\omega(B_0^z(t)^2),\qquad M(T)=1+\sup_{0\le v\le T}V(v).
$$
This variance is the derivative at zero bias of the transfer across that bond for initial magnetizations $\pm h/4$, by [the transfer identity](../cut/README.md). In particular it is nonnegative. There is no assumption of monotonicity. Write $\mathcal L=[H,\cdot]$ on the ordinary tracial operator Hilbert space, $\mu$ for its spectral measure at $j$, and $N(a)=\mu([-a,a])$.

**Results of the argument.** There are constants $c,\rho>0$ such that
$$
 \limsup_{t\to\infty,\ t\ {\rm dyadic}}\frac{V(t)}{\sqrt t}>0,
 \qquad
 \limsup_{a\downarrow0}\frac{N(a)}{a^{3/2}}>0,                      \tag{1}
$$
and for every sufficiently large $T$,
$$
 |\{t\in[T,2T]:V(t)\ge cT^{2/5}\}|\ge \rho T.                     \tag{2}
$$
The window assertion uses Lebesgue measure. We also locate the first witnesses in (1) within every sufficiently large dyadic power window $[T^{1/16},T]$. For comparison, the [earlier single-cut estimate](../cut/README.md) was of order $(T/\log T)^{1/3}$ in this type of window. Here we only treat the zero-bias derivative. The power $2/3$ and the predicted coefficient of the transfer are not derived. The two lower bounds have **different time quantifiers**.

The starting tools are ordered charges and time doubling as in [Hexagon 2612.04305v1](https://hexagonmath.org/pdf/2612.04305v1), the two-endpoint identity in the linked note, and the moment subdivision idea of [the earlier packet argument](../push/tails/README.md). We develop the necessary packet bounds using only the physical-bond second moment.

## 1. Packet moments and a genuine four-point estimate

For a box let $Y_r(s)=r^{-1}\sum_{i\in I}B_i^a(s)$, where $I$ has $r$ consecutive indices. Bounds are uniform in the axis and position. Use dyadic lengths $r\ge1$, and tracial Schatten norms. We use two versions of an elementary moment recursion.

* If $V(r)\le C\sqrt r$ for dyadic $r\ge1$, then $\|Y_r(r)\|_{32}\le C' r^{1/4}$. This version requires no non-dyadic assumption.
* At a fixed horizon $T$ put $M=M(T)$. For dyadic $r\le T$ and $0\le s\le r$,
$$
 \|Y_r(s)\|_{32}\le C\sqrt M\max(1,r/M)^{1/16}.                  \tag{3}
$$
Here and below $C$ in the second version is independent of $T$.

To prove both, take a fixed large power of two $n$, put $b=r/n$, and divide the time into $n$ equal steps. By the cocycle, Minkowski and invariance of the norms,
$$
 \|Y_r(s)\|_p\le
 \left\|\sum_{i=1}^n Y_{b,i}(s/n)\right\|_p ,
$$
where the right side uses consecutive subboxes at the same time. For $s\le r$ localize each to its interval enlarged by $C_*b$ at both ends using trace conditional expectation. The operator norm error is at most $C e^{-cb}$ by [finite-range Lieb–Robinson propagation](https://arxiv.org/abs/1004.2086). This follows by integrating local-current approximation up to time $b$, with a buffer larger than the velocity times $b$. The projections are centered. A fixed number of colors, independent of $n$, gives independent commuting variables within each color. Consequently, writing $D_p$ and $D_2$ for the maximal subbox norms,
$$
 \|Y_r(s)\|_p\le C_p(n^{1/p}D_p+\sqrt n D_2)+C n e^{-cb}.          \tag{4}
$$
For the scalar estimate expand the even moment after coloring, discard terms with singleton indices, and bound each multiplicity $m\ge2$ by interpolation between $2$ and $p$. A term with $k$ distinct indices is bounded by a constant times a weighted geometric mean of $nD_p^p$ and $(nD_2^2)^{p/2}$, with weight $(p-2k)/(p-2)$ on the first. There are only finitely many multiplicity patterns at fixed $p$. The projected norms are contracted in both exponents.

In the first version take $p=32$ and $s=r$. We have $D_2\le C b^{1/4}$ by the triangle inequality. Against the inductive target the top-moment coefficient is $C_{32} n^{1/32-1/4}$, made less than $1/2$ by the fixed choice of $n$. The variance term and base lengths are covered by increasing the induction constant. For the second version take $p=32$ and use $D_2\le\sqrt M$. If $r\ge nM$ the top coefficient is $C_{32}n^{1/32-1/16}$. When $r<nM$, $\|B_i^a(s)\|_p\le C_p\sqrt r$ for $s\le r$ suffices. For this last estimate use an open comparison chain with both boundaries farther than $C_*r$ from the bond. The current integral is a difference of right-segment spin sums before and after evolution. Both have a subgaussian trace distribution with scale $O(\sqrt r)$. The infinite-chain comparison error is exponentially small by the same localization estimate. This closes both recursions.

For dyadic $s\ge r$ one may split time into $s/r$ steps of length $r$, paying the factor $s/r$. For either version $\|B_i^a(s)-Y_r(s)\|_p\le C_p\sqrt r$ when the box starts at $i$. Indeed the difference of any two transfers is the change of the intervening spin sum by continuity. In the first version choose $r$ dyadic comparable to $s^{4/5}$. Then
$$
 \|B_i^a(s)\|_{32}\le C(\sqrt r+s r^{-3/4})\le C s^{2/5},\qquad
 \|B_i^a(s)\|_4^2\le C s^{33/50}.                                  \tag{5}
$$
The last estimate interpolates exponents $2$ and $32$ with weights $7/15,8/15$. For the second version take $M\le s\le T$ and $r$ dyadic comparable to $M(s/M)^{3/4}$, rounding down. Then
$$
 \|B_i^a(s)\|_{32}\le C\sqrt M (s/M)^{3/8},\qquad
 \|B_i^a(s)\|_4^2\le C M(s/M)^{2/5}.                              \tag{6}
$$
Indeed the packet term has exponent $1-3/4+3/64<3/8$. Interpolating the second and 32nd norms gives weight $8/15$ on the latter. For $1\le s<M$ use instead $\|B_i^a(s)\|_4^2\le Cs$ from the comparison chain.

For $K_i(s)=(U_s B_i(s))\times B_i(s)$, using Jordan cross products, write $[K^z]^L$ for a length-$L$ average. By Hölder and the same disjoint-support covariance bound as [the area estimate (3)](../push/area.md),
$$
 \|[K^z(s)]^L\|_2\le C\sqrt{s/L}\,D(s),\qquad
 \|[K^z(s)]^L\|_1\le C V(s),                                     \tag{7}
$$
where $D(s)=s^{33/50}$ in the first version, and $D(s)=\min\{s,M(s/M)^{2/5}\}$ in the second. The second-norm estimate sums a true four-point function. The covariance tail is uniformly summable beyond a sufficiently large multiple of $s$ using localized disjoint copies, and $D(s)\ge1$ on the scales used. This controls the sum without postulating Gaussian factorization.

## 2. The single-cut square-root subsequence

Suppose that along arbitrarily large dyadic $T$ one has $V(s)\le\eta\sqrt s$ on every dyadic $s\in[T^{1/16},T]$, where $0<\eta\le1$ is a small fixed constant. In this window version the first packet estimate remains valid at dyadic lengths $r\ge T^{4/25}$ through $T$. Indeed, take $n$ large enough for the coefficient $C_{32}n^{1/32}$ in (4) to be at most $n^{1/16}$. At $r<nT^{1/16}$ the crude open-chain bound $C\sqrt r$ is $O_n(T^{1/32})$. Iterating (4) from the first scale where $b=r/n$ is in the window gives
$$
 \|Y_r(r)\|_{32}\le C_n\big[r^{1/4}+T^{1/32}(r/T^{1/16})^{1/16}\big].
$$
The second term is absorbed once $r\ge cT^{4/25}$ for any fixed $c>0$, since $1/32+(4/25-1/16)/16<1/25$. Thus (5) applies when $s\ge T^{1/5}$, and at smaller $s$ one can use $D(s)=Cs$ in (7) by the crude open-chain estimate. Use dyadic $T$ and $L$ the largest dyadic at most $T^{3/4}$. Keep the averaged ordered charge $Q$ of [the width proof, §3](bound.md), and take $P(t)$ to be the sum of $B_i^z(t)$ on the middle box of length $L/4$, a fixed positive distance in units of $L$ from every endpoint. Then $\|P(t)\|_2\le L\sqrt{V(t)}$, $\|Q\|_2\le C L$, and $(P(T),Q)/(LT)=O(\sqrt\eta)$. Its short-time overlap tends to $1/32$ by Pauli orthogonality and the [boundary localization argument](../push/center/README.md). Consequently for $P'=U_tP(t)$,
$$
 c\le\sum_{c_*L/2\le t<T,\ t\ {\rm dyadic}}
 \frac{|(P',(U_t-1)Q)|}{2tL}.                                  \tag{8}
$$
Here $\eta$ is chosen sufficiently small. The positive constant $c_*$ may be decreased so the first time step divides $L/4$ exactly on the dyadic grid. For $t\ge L/4$, split the current integral into time steps of length $L/4$ and use the first packet estimate. For $c_*L/2\le t<L/4$, split the probe spatially into length-$t$ boxes. This gives
$$
 \|P'\|_8\le CLt^{1/4}(t/L)^{3/4},\qquad
 \|P'\|_{8/3}\le CLt^{1/4}(t/L)^{1/4}.                           \tag{9}
$$
The fixed ratio $c_*$ is allowed in the constants. The second estimate interpolates with $\|P'\|_2\le C L t^{1/4}$.

Apply the [exact interval identity](../push/center/README.md)
$$
 (U_t-1)Q_{(a,b]}=(B_a(t)+B_b(t))\times(S_{(a,b]}+U_t S_{(a,b]})/2
                  +A_a(t)-A_b(t).
$$
Each boundary product paired with the probe costs, after normalization, at most
$$
 C\,\frac{Lt^{1/4}(t/L)^{1/4}\sqrt{V(t)}\sqrt L}{tL}
 = C\frac{\sqrt{V(t)}}{t^{1/4}}(L/t)^{1/4}.
$$
This is Hölder with exponents $8/3,2,8$. The spin sum at either endpoint has eighth norm $O(\sqrt L)$. The factors $(L/t)^{1/4}$ sum geometrically, so the total endpoint cost is $O(\sqrt\eta)$ with a constant independent of $\eta$.

For the remaining two length-$L$ averages of $A^z(t)$ expand the doubling $A(2s)=(1+U_s)A(s)+K(s)$ from $s=1$. The base average has norm $O(1/\sqrt L)$ by locality and centering. For the $O(t/s)$ translates at each scale use (7), also taking the minimum with the direct $O(D(s))$ bound. Sum the resulting normalized costs in (8), using $\sum_{t\le T,\ {\rm dyadic}}t^{1/4}\le C T^{1/4}$. They are bounded by
$$
 C T^{1/4}\left[
 L^{-1/2} + \sum_{s<T^{1/5}}\sqrt{s/L}
 + \sum_{s\ge T^{1/5}}\min(1,\sqrt{s/L})\,s^{33/50-1}
 \right]
 \le C T^{1/4}\left[L^{-1/2}(1+T^{1/10})+L^{-17/50}\right].       \tag{10}
$$
Both sums run over dyadic $s\ge1$. In the last one the terms rise geometrically up to $L$ and fall geometrically beyond it. The largest powers of $T$ are $-1/40$ and $-1/200$, both strictly negative. Thus (8) is impossible for small fixed $\eta$ and sufficiently large $T$. This proves the asserted square-root subsequence with the power-window localization.

Finally $V(t)=\int 2(1-\cos(t\lambda))\lambda^{-2}\,d\mu(\lambda)$ with multiplier $t^2$ at zero. If $N(a)=o(a^{3/2})$, use the bound $\min(t^2,4/\lambda^2)$ on $|\lambda|\le1/t$ and successive dyadic shells out to fixed small frequency. The resulting geometric sum is $o(\sqrt t)$, with a bounded contribution outside. This contradicts the time-domain result and proves both claims in (1).

## 3. A uniform mixed moment for arbitrary horizons

The argument for (2) uses just one short-time increment at a time comparable to $L$, paired against a long current. It needs a uniform endpoint estimate to avoid a logarithmic loss. Fix $M=M(T)$ and a dyadic scale $r\le T$. Allow any subintervals $I,J$ of length at most $r$, not necessarily in the same place. Define
$$
 Y=r^{-1}\sum_{i\in J}B_i^a(s),\qquad G=r^{-1/2}\sum_{i\in I}S_i^b .
$$
The denominator of a partially filled box stays unchanged. The proof of (3) applies verbatim to such boxes by intersecting $J$ with the subdivision, including empty pieces. We claim
$$
 \|Y G^4\|_2\le C\sqrt M \quad (0\le s\le r).                      \tag{11}
$$
All spin moments of fixed order are bounded independently of $r$. We will also need to move $G$ in time. For $|w|\le T$,
$\|U_wG-G\|_2\le2\sqrt{M/r}$ by spin continuity. The bound for negative times follows by invariance. Interpolating with the sixth moment gives $\|U_wG-G\|_4\le C\min(1,(M/r)^{1/8})$. Therefore
$$
 \|Y((U_wG)^4-G^4)\|_2\le C\sqrt M .                            \tag{12}
$$
Expand the difference of powers in the given order. Use (3) for $Y$ in exponent $32$, the difference in exponent $4$ and each remaining spin factor in exponent $96/7$. The reciprocal exponents sum to $1/2$, and $1/8>1/16$ pays for the factor in (3).

For (11) use induction on $r$, dividing time into $n$ pieces and the current interval into $n$ subboxes of scale $b=r/n$, with $n$ a sufficiently large fixed dyadic integer. For a time step undo its common time translation. By (12), replacing the translated spin power by $G^4$ costs $O(\sqrt M)$ per time step before space subdivision. In each subbox term the current $Y_b$ now runs for $s/n\le b$. Localize it to its subbox enlarged by $C_*b$ as in (4). Split $G$ into near and far sums using this interval. Since the two spin sums commute,
$|G|^8\le 2^7(|G_{\rm near}|^8+|G_{\rm far}|^8)$.
Trace this inequality against $Y_b^2$. The far contribution costs at most $C\sqrt M$ after taking square roots by disjoint factorization for the localized current, whose second norm is bounded by $\sqrt M$. The exponentially small localization error times the eighth moment is harmless. For the near contribution its supporting interval has length at most $K b$ with $K$ a fixed dyadic integer independent of $n$. Write $Y_b$ as a partially filled box at scale $K b$ times $K$, and $G_{\rm near}$ as a partially filled spin sum at that scale times $\sqrt{K/n}$. If the inductive constant is $C_0$, the near term costs at most $K^3 n^{-2} C_0\sqrt M$. There are at most $n^2$ space-time pieces with coefficient $1/n$. Thus the coefficient of the inductive constant is $O_K(n^{-1})$. Choose $n>K$ sufficiently large, and then enlarge $C_0$ to absorb the other terms and the bounded base scales. This proves (11).

For $r\le s\le T$ split the current into at most $2s/r$ intervals of duration at most $r$. Undoing time translations and applying (11)–(12) gives $\|Y(U_wG)^4\|_2\le C (s/r)\sqrt M$ when $w=0$ or $s$. By Hölder on the spectral measure of $U_wG$ with positive weight $Y^2$,
$$
 \|Y U_wG\|_2\le C\sqrt M\max(1,s/r)^{1/4}
 \qquad(0\le s\le T,\quad w=0\text{ or }s).                    \tag{13}
$$
The same estimate holds for the reversed order by adjunction.

## 4. A short block and one long sum

For dyadic $L$ large and $s_0=c_0 L$ with a fixed sufficiently small dyadic $c_0>0$, assume $s_0\ge1$ and $L\le T$. For the averaged charge $Q$ used in (8) we have
$$
 \|(U_{s_0}-1)Q\|_2\le C\sqrt{LM}.                              \tag{14}
$$
For the two averages of $A$, the base and the doubling terms in (7) cost at most
$$
 \frac{C s_0}{\sqrt L}\left(
  1+\sum_{s\le M}\sqrt s+\sum_{s>M} M^{3/5}s^{-1/10}
 \right)\le C\sqrt{LM}.
$$
Here the sums are over dyadic times starting at one and may be restricted to those below $s_0$. The two geometric series meet at $s=M$.

For clarity, the endpoint terms in (14) are averaged **before** taking the norm. For a fixed right endpoint $b$ the left-boundary contribution is a sum, at time $w=0$ or $s_0$, of products in
$$
 L^{-1}\sum_{a=-L+1}^{0} B_a(s_0)\times U_w S_{(a,b]} .
$$
The spin sum on $(0,b]$ is common. Divide it into at most two length-$L$ boxes and apply (13) to obtain cost $O(\sqrt{LM})$. For the triangular part $a<j\le0$, split the length-$L$ interval into halves recursively. At side $r=L/2,L/4,\ldots,1$ there are $L/(2r)$ products of disjoint length-$r$ index boxes covering this triangle exactly. Each product of sums costs at most $C r^{3/2}\sqrt M (L/r)^{1/4}$ by (13). Including the $1/L$ prefactor the total cost is at most
$$
 C\sqrt{LM}\sum_{r=L/2,L/4,\ldots,1} (r/L)^{1/4}.
$$
For the right boundary use the common part up to $L-1$ and the triangle $L\le j\le b$ in the right endpoint range. Its diagonal of single sites satisfies the same bound at $r=1$. This proves (14), including both orders of the Jordan products.

Take $T$ dyadic, $L$ the largest dyadic at most $T^{4/5}$ and $m=T/s_0$. Consider $d(t)=(P(t),Q)/(tL)$ as before. The current cocycle and a finite interchange of sums give
$$
 T[d(T)-d(s_0)]
 =\sum_{q=1}^{m-1}
  (P((m-q)s_0),(U_{-s_0}-1)Q)/L .
$$
Indeed expand the difference as the sum over $i=0,\ldots,m-1$ of $(P(s_0),(U_{-i s_0}-1)Q)/L$, then telescope the second factor and sum first along the translates of $P(s_0)$. This is the short-block summation used in [the zero-momentum argument](../next/total/README.md), now with the ordinary tracial pairing. Since $\|P(v)\|_2\le L\sqrt M$ throughout and $\|Q\|_2\le CL$, (14) and the fixed positive short overlap imply
$$
 1\le C\left(\frac{L\sqrt M}{T}+\frac{M}{\sqrt L}\right).
$$
Thus $M(T)\ge cT^{2/5}$, including arbitrary large real $T$ by monotonicity.

Finally put $\mathcal V(T)=\int T^2/(1+T^2\lambda^2)\,d\mu(\lambda)$. The spectral multiplier bounds give $\sup_{0\le v\le2T}V(v)\le C\mathcal V(T)$ and
$\int_T^{2T}V(v)\,dv/T\ge c\mathcal V(T)$. For the latter, the ratio of $\int_1^2 2(1-\cos ux)x^{-2}du$ to $(1+x^2)^{-1}$ is positive and continuous, with positive limits at zero and infinity. Hence a fixed fraction of the interval attains $c'\mathcal V(T)$ or more, proving (2). Equivalently the physical-bond Lorentzian spectral weight satisfies
$$
 m(s)=\int \frac{s^2}{s^2+\lambda^2}\,d\mu(\lambda)\ge c s^{8/5}
 \quad\text{for all sufficiently small }s>0 .
$$
This does not give a hard-window bound of that same order at every frequency. The hard-window assertion in (1) uses a separate argument.
