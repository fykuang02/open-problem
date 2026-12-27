# Cancellation across time scales in the XXX angular integral

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Interval charge](../../push/center/README.md) · [Previous two-scale bound](../../push/area.md) · [Checks](check.py) · [Output](check_output.txt)

**Intermediate argument.** The [two-box argument](../bound.md) improves the final exponent. The one-box derivation here records the cancellation and a separate check.

## 1. Statement and inputs

This is a further bound on the full linear-response width. As in [the area note](../../push/area.md), the spin-half Hamiltonian is $H=\sum_i S_i\cdot S_{i+1}$ with $S^a=\sigma^a/2$, $U_s$ denotes the Heisenberg dynamics, $\omega$ the product trace, and $\|\cdot\|_p$ the normalized tracial Schatten norm. Use Jordan cross products $(E\times F)^a=\sum_{bc}\varepsilon_{abc}(E^bF^c+F^c E^b)/2$. They are bilinear, antisymmetric even for noncommuting components, and intertwine the dynamics. Write $J_i=S_i\times S_{i+1}$, $B_i(t)=\int_0^t U_v J_i\,dv$,
$[E]^r_i=r^{-1}\sum_{a=0}^{r-1}E_{i+a}$ and
$$
 W(t)=\sup_{r\ge1}\sqrt r\,\|[B^z(t)]^r_0\|_2 .
$$
Lengths are integers. A further dyadic cancellation in the local angular integral gives
$$
 \limsup_{t\to\infty}\frac{W(t)}{t^\nu}=\infty
 \qquad\left(\nu<\nu_1=\frac{89-\sqrt{433}}{104}\right).
 \tag{1}
$$
This concerns the entire width envelope. It is neither a pointwise lower bound for a single bond nor a proof of the $2/3$ exponent. We follow the ordered-charge and doubling method originating in [Hexagon 2612.04305v1, §§2–3](https://hexagonmath.org/pdf/2612.04305v1). The improvement over our earlier area bound is to separate a compact spin primitive before estimating a two-interval product. Its large contribution cancels identically across adjacent dyadic scales.

Suppose $W(t)\le C t^\nu$ for $t\ge1$. By enlarging the exponent if necessary, take $0.6535<\nu<\nu_1$. Put $H_t=\log(2t)$. We will suppress powers of $H_T$ by writing $\lesssim_{\log}$ in estimates for $1\le t\le T$. Only fixed finite powers occur. By isotropy and [the area note, (2)](../../push/area.md), uniformly in $r$ and $i$,
$$
 \|[B^a(t)]^r_i\|_2\le C t^\nu/\sqrt r,\qquad
 \|B_i^a(t)\|_4\le C t^{\nu/2} H_t^{1/2}.
 \tag{2}
$$

## 2. A cancellation for two consecutive transfers

Use the one-bond angular integral $A_i$ from the interval note. It obeys
$$
 A_i(2s)=A_i(s)+U_s A_i(s)+K_i(s),\qquad
 K_i(s)=(U_s B_i(s))\times B_i(s).
$$
Fix a dyadic length $u$ for now. We use the same $u$ throughout every time block. Define
$$
 M_i=u^{-1}\sum_{b=1}^u\sum_{j=1}^b S_{i+j},\qquad
 C_i(s)=[B(s)]^u_{i+1},\qquad D_i(s)=B_i(s)-C_i(s)=(U_s-1)M_i .
$$
The last identity follows from the continuity equation. Define $F_i(s)=(U_s M_i)\times M_i=D_i(s)\times M_i$. Then
$$
 (U_s D_i(s))\times D_i(s)
 =(1+U_s)F_i(s)-F_i(2s).
$$
Indeed the left side is $(U_{2s}M_i-U_s M_i)\times(U_s M_i-M_i)$, and the term with two identical arguments vanishes. Hence
$$
 \begin{aligned}
 (A_i+F_i)(2s)&=(1+U_s)(A_i+F_i)(s)+E_i(s),\\
 E_i(s)&=(U_s C_i(s))\times B_i(s)+(U_s D_i(s))\times C_i(s).
 \end{aligned}
 \tag{3}
$$
In particular one may pair the surviving products with a probe in $L^4$ rather than bounding all three factors in $L^2$. For each component,
$$
 \|E_i^a(s)\|_{4/3}\le C s^{3\nu/2}H_s^{1/2}/\sqrt u .
 \tag{4}
$$
Use (2) for $C_i$ in $L^2$, and for $B_i$ and $D_i$ in $L^4$ by convexity. This estimate requires no decorrelation assumption.

## 3. End terms and the base scale

We use (3) from time $u$ upwards. For $L\ge u$ and $u\le t$, we claim
$$
 \begin{aligned}
 \|[F^z(u)]^L_i\|_2&\le C u^\nu H_u^{3/2}\sqrt{u/L},\\
 \|[F^z(t)]^L_i\|_2&\le C t^{\nu/2}H_t^{1/2}\sqrt u.
 \end{aligned}
 \tag{5}
$$
For the second bound apply Hölder and (2) term by term. The fourth norm of each component of $M_i$ is at most $C\sqrt u$ by independence of initial spins along the chosen axis.

For the first bound start with a block $I$ of at most $u$ consecutive indices. We show
$$
 \left\|\sum_{i\in I} F_i^z(u)\right\|_2\le C u^{1+\nu} H_u^{3/2}.
 \tag{6}
$$
For a fixed $1\le b\le u$ consider the lattice strip of ordered pairs $i\in I,\ i<j\le i+b$. Decompose it into maximal dyadic squares of side $r\le u$ in the integer lattice. This is an exact partition into products of intervals, down to side one. There are at most $C u/r$ squares at each dyadic side. For $r<u$, the parent of a maximal square meets the complement of the strip. Hence all such squares lie within distance $O(r)$ of its four edges of total length $O(u)$, with total lattice area at most $C ur$. The largest side is immediate from the area bound.

On any such rectangle $I_1\times I_2$ the contribution is $(\sum_{i\in I_1} D_i(u))\times(\sum_{j\in I_2} S_j)$. Each component of the first sum has $L^2$ norm at most $2\sqrt r\,C u^\nu$ by (2) and averaging translates. Its operator norm is at most $Cru$. The spin sum at time zero has subgaussian tails at scale $\sqrt r$. Truncate its spectrum at $C_*\sqrt{r H_u}$ so that the bad projection has trace at most $(2u)^{-16}$, increasing $C_*$ if needed. On the good part either order of multiplication costs at most $C r u^\nu \sqrt{H_u}$ in $L^2$. On the bad part use the operator norm bound, $\|\sum_{j\in I_2} S_j^a\|_\infty\le r/2$, and the square root of the bad trace. This proves the same estimate without truncation. Sum first over squares at a fixed side and then over dyadic sides. Averaging the resulting uniform estimate over $b$ proves (6).

Partition the interval of length $L$ into blocks of length $u$ with a possible shorter last block. For each block use (6). The translates of these sums have exponentially small covariance beyond a fixed number of blocks: each $F_i$ is centered by rotations and is made from an initial spin packet of diameter $u$ and its evolution for time $u$. More explicitly, for blocks separated by $n$ block spacings with $n$ sufficiently large, truncate the evolved individual spins to radius $nu/4$ by trace conditional expectation. The truncated sums can be centered and have disjoint support. Finite-range [Lieb–Robinson localization](https://arxiv.org/abs/1004.2086) gives total covariance error at most $C(1+u)^6 e^{v u-cnu/4}$ for fixed $c,v>0$. This tail is summable with bounded total once the fixed block threshold is chosen sufficiently large. Cauchy–Schwarz and (6) handle the nearer blocks. Taking the square root of the resulting variance costs $C\sqrt{L/u}$ times the bound in (6), proving the first line of (5).

By [the area bound (4)](../../push/area.md), $\|[A^z(u)]^L_i\|_2\le C u^{\nu+1/2}H_u/\sqrt L$ when $u\le L$. This uses the pre-summation estimate there: for dyadic $s\le u$, sum $(u/s)\sqrt{s/L}s^\nu H_s$ and use $\nu>1/2$.

## 4. Pairing with the probe

Take a dyadic horizon $T$ and integer $L=\lfloor c_0 T^{2-2\nu}\rfloor$, with $c_0$ sufficiently small. For $\alpha\in(0,1)$ chosen below let $u$ be the largest dyadic at most $L^\alpha$. Let $P(t)=\sum_{\lceil L/3\rceil\le i\le\lfloor 2L/3\rfloor} B_i^z(t)$ and $Q$ the average of $Q_{(a,b]}^z$ over $-L+1\le a\le0$, $L\le b\le 2L-1$ independently, where $Q_I=\sum_{i<j,\ i,j\in I} S_i\times S_j$. The probe obeys
$$
 \|P(t)\|_2\le C\sqrt L\,t^\nu,\qquad \|P(t)\|_4\le C L t^{\nu/2}H_t^{1/2}.
$$
Write $d(t)=(P(t),Q)/(tL)$ for the tracial pairing. We use the displacement and doubling argument of [the area note, §5](../../push/area.md). Every probe bond then lies a distance of order $L$ from both endpoints of each interval. The short-time static overlap $d(t)$ is bounded below by a fixed positive constant for $0<t\le c_*L$ by locality, and $|d(T)|$ is less than half that constant by $\|Q\|_2\le CL$ and the choice of $c_0$. We must therefore have
$$
 c\le\sum_{\substack{c_*L/2\le t<T\\ t\ {\rm dyadic}}}
     \frac{|(P(t),(U_{-t}-1)Q)|}{2tL}.
 \tag{7}
$$

Use [the interval identity (3)](../../push/center/README.md) at positive time, moving $U_{-t}$ onto $P(t)$ by tracial invariance to estimate the absolute pairing with $\Delta_t Q=(U_t-1)Q$. Each endpoint product costs at most $C\sqrt L\,t^{\nu/2}H_t^{1/2}$ in $L^2$. In the remaining difference of two length-$L$ averages of $A^z(t)$, expand (3) from time $u$ to $t$. In unnormalized time there are $t/u$ translates of the base term $(A+F)(u)$ and $t/s$ translates of $E(s)$ at dyadic $u\le s<t$. Finally subtract $F(t)$. Time translates preserve all tracial norms. Use the probe's $L^2$ norm against the endpoints, base terms and final $F(t)$, and its $L^4$ norm against (4). The summand in (7) is bounded up to logarithms by
$$
 t^{3\nu/2-1}
 + t^\nu u^{\nu-1/2}/L
 + \frac{t^{\nu/2}}{\sqrt u}\sum_{u\le s<t,\ s\ {\rm dyadic}} s^{3\nu/2-1}
 \le C\left[t^{3\nu/2-1}
 + t^\nu u^{\nu-1/2}/L
 + t^{\nu/2}u^{-3(1-\nu)/2}\right].
 \tag{8}
$$
The endpoint estimate covers the final $F(t)$ since $u\le L$. The inner sum is geometric since $\nu<2/3$.

Independently, [the area note, (6)](../../push/area.md) bounds each summand up to logarithms by
$$
 L^{1/6} t^{4\nu/3-1}. \tag{9}
$$
Indeed $t^\nu\le L$ for all the dyadic times at issue once $T$ is large and $L\le C t$ throughout their range.

## 5. Optimization

Use (8) for $t\le L^\beta$ and (9) for $t>L^\beta$. The inequalities needed for every summand to decay at a strictly positive power, ignoring the fixed logarithms, are
$$
 \beta>\frac{1}{6-8\nu},\qquad
 \frac{\beta\nu}{3(1-\nu)}<\alpha<\frac{1-\beta\nu}{\nu-1/2}.
$$
The first bound on $\alpha$ is less than one for $\beta$ sufficiently near its lower threshold in the stated range of $\nu$. The two bounds on $\alpha$ are compatible exactly when $\beta\nu(5/2-2\nu)<3(1-\nu)$. At the limiting value of $\beta$ this reduces to $52\nu^2-89\nu+36>0$, true for $\nu<\nu_1$ in our range. Choose $\beta$ slightly above the lower threshold while keeping the strict inequalities. The right side of (7) then tends to zero, proving (1).
