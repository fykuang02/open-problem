# A smaller long-time four-point obstruction for the isotropic chain

[PC-14065](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Area identity](../push/center/README.md) · [Previous exponent](../push/area.md) · [First cancellation argument](symmetry/README.md) · [Checks](check.py)

## 1. Statement

Let $\nu_c$ be the unique real root of
$$
 10\nu_c^3-29\nu_c^2+33\nu_c-12=0,\qquad
 \nu_c=0.657113111778886\ldots .
$$
Use the spin-half chain $H=\sum S_i\cdot S_{i+1}$ with $S=\sigma/2$, the normalized infinite-temperature trace $\omega$, $U_t$ its Heisenberg evolution, $J_i=S_i\times S_{i+1}$ and $B_i(t)=\int_0^t U_v J_i\,dv$. All products in a cross product are Jordan products $X\circ Y=(XY+YX)/2$. Write $[X]^m_i=m^{-1}\sum_{a=0}^{m-1}X_{i+a}$, and let $\|\cdot\|_p$ be the tracial Schatten norm. For
$$
 W(t)=\sup_{m\ge1}\sqrt m\,\|[B^z(t)]^m_0\|_2
$$
we obtain the unconditional restriction
$$
 \limsup_{t\to\infty} W(t)/t^\nu=\infty \qquad (\nu<\nu_c).       \tag{1}
$$
In fact it suffices to take the limsup over dyadic times. Consequently this excludes full sharp-wall transfer profiles whose heights and widths are both $O(t^\nu)$ with the same absolute tail control, for any such $\nu$. As in [the earlier comparison with the positive second moment](../push/area.md),
$$
 W(t)^2\le\sum_j|\omega(B_0^z(t) B_j^z(t))|,\qquad
 W(t)^2\le \chi\sum_x x^2\max(p_x(t),0),\quad
 \chi=1/4,\quad p_x(t)=\omega(S_0^z U_t S_x^z)/\chi.
$$
There is no deduction that the signed second moment or the single-cut variance obeys the same power lower bound.

The starting point is the ordered charge and doubling strategy of [Hexagon 2612.04305v1, §§2–3](https://hexagonmath.org/pdf/2612.04305v1). We use a cancellation across successive time scales, place **one spatial average on each of two transfer factors**, then truncate the probe in the pairing with the whole charge change. The result uses the connected term only in a specific signed combination of time scales. It does not give the proposed pointwise bound for every individual connected correlator.

Suppose to the contrary $W(t)\le Ct^\nu$ on all dyadic $t\ge1$, increasing $\nu$ if needed to $0.657<\nu<\nu_c$. In particular $\|[B^a(t)]^m_i\|_2\le Ct^\nu/\sqrt m$ by rotations. We write $\lesssim_{\log}$ for an inequality up to a constant and a fixed power of $\log(2t)$ for times through $t$. Under this hypothesis [the fourth moment bound (2)](../push/area.md) gives $\|B_i^a(s)\|_4\lesssim_{\log}s^{\nu/2}$ at each dyadic $1\le s\le t$.

## 2. A telescoping part of the four-point term

Write the angular integral as
$$
 A_i(t)=\int_0^t\left[(U_v J_i)\times B_i(v)+U_v(S_i+S_{i+1})/2\right]dv .
$$
It satisfies $A_i(2s)=(1+U_s)A_i(s)+K_i(s)$ with $K_i(s)=(U_sB_i(s))\times B_i(s)$. Fix a dyadic width $u$. Define
$$
 C_i(s)=u^{-2}\sum_{a,b=0}^{u-1} B_{i+1+a+b}(s),\qquad
 M_i=u^{-2}\sum_{a,b=0}^{u-1}\sum_{j=1}^{1+a+b} S_{i+j},\qquad
 D_i(s)=B_i(s)-C_i(s)=(U_s-1)M_i .
$$
Set $F_i(s)=(U_s M_i)\times M_i$. Then $(U_sD_i)\times D_i=(1+U_s)F_i(s)-F_i(2s)$ and hence
$$
 (A+F)_i(2s)=(1+U_s)(A+F)_i(s)+E_i(s),                        \tag{2}
$$
$$
 E_i=(U_s C_i)\times B_i+(U_s B_i)\times C_i-(U_s C_i)\times C_i .
$$
This is the exact same cancellation as [the single-box construction](symmetry/README.md), with a two-box smoothing. It removes the entire product of the two compact differences, including its connected correlations, from the interior of the time sum.

For $u\le L$ and $s\ge u$, each length-$L$ average and each component satisfy
$$
 \|[E(s)]^L\|_2\lesssim_{\log}s^\nu,\qquad
 \|[E(s)]^L\|_1\le C s^{2\nu}/u.                                \tag{3}
$$
The first estimate follows directly by the fourth-moment bound. For the term with two smooth factors in the second, use $\|C_i(s)\|_2\le Cs^\nu/\sqrt u$ and tracial Hölder. For a term with one smooth factor, take the interval of averaging to be $I$. With $Y_j=[B(s)]^u_{j+1}$ the exact reindexing is
$$
 \frac1L\sum_{i\in I}(U_s C_i)\times B_i
 =\frac1L\sum_{j\in I+\{0,\ldots,u-1\}}(U_sY_j)\times
      \left(\frac1u\sum_{\substack{0\le a<u\\j-a\in I}} B_{j-a}\right).
$$
The second factor averages a consecutive subinterval of size $m\le u$ with denominator $u$, so has second norm at most $Cs^\nu\sqrt m/u$. There are at most $L+u$ values of $j$. The other term has the same bound with the time evolution on the opposite leg. These estimates keep the end strips, including incomplete boxes. This $L^1$ gain is useful only after dealing with the tails of the dual probe.

For $t\ge u$ and $L\ge u$ we will also use
$$
 \|[(A+F)^z(u)]^L\|_2\lesssim_{\log}u^\nu\sqrt{u/L},\qquad
 \|[F^z(t)]^L\|_2\lesssim_{\log}\sqrt{u t^\nu}.                  \tag{4}
$$
For $A$ the first estimate follows from the dyadic sum in [the earlier proof, §3](../push/area.md), restricted to $s\le u$. For $F(t)$ use $F=D\times M$, Hölder, the fourth-moment bound and $\|M_i^a\|_4=O(\sqrt u)$. For $F(u)$ the gain in the first estimate uses spatial averaging. We spell out the argument to avoid any assumption that the uncompensated fields are independent.

On a block of at most $u$ consecutive $i$, expand $M_i$ as the stated convex mixture of spin segments of length $b'\le2u$. For each $b'$ tile the strip $i<j\le i+b'$ over that block with maximal dyadic squares. At side $r\le u$ there are $O(u/r)$ squares, since the parent meets the complement and the area within $O(r)$ of the strip boundary is $O(ur)$. At side $u$ the total area suffices. Each square contributes the product of a sum of $D_i(u)$ of second norm $\le C\sqrt r\, u^\nu$ and a sum of $r$ spins. Clip the latter at $C_0\sqrt{r\log(2u)}$. The tail is negligible by the spin distribution and the bound $O(ru)$ on the operator norm of the first sum. Summing the resulting $O_{\log}(r u^\nu)$ over squares gives block second norm $O_{\log}(u^{1+\nu})$. Split the length $L$ average into these blocks. Rotations center the products. At separations exceeding a fixed number of blocks, [finite-speed localization](https://arxiv.org/abs/1004.2086) and product trace bound the covariance at block distance $n$ by $C(1+u)^6 e^{v u-cnu}$ with fixed positive constants, after localizing to disjoint enlarged supports. Cauchy–Schwarz covers all nearer pairs. This gives square-root addition over blocks and proves (4).

## 3. Clip the probe before splitting the charge

Choose dyadic $T$ large, $L=\lfloor c_0 T^{2-2\nu}\rfloor$ with fixed small $c_0>0$, and the probe $P(t)=\sum_{\lceil L/3\rceil\le i\le\lfloor2L/3\rfloor}B_i^z(t)$. Average $Q_{(a,b]}^z=\sum_{a<i<j\le b}(S_i\times S_j)^z$ independently over $-L+1\le a\le0$, $L\le b\le2L-1$, calling the result $Q$. Define $\Delta_t=U_t-1$. As in [the earlier proof, §§4–5](../push/area.md), with $P'=U_tP(t)$,
$$
 c\le\sum_{\substack{c_*L/2\le t<T\\t\ {\rm dyadic}}}
 \frac{|(P',\Delta_t Q)|}{2tL}.                                \tag{5}
$$
Indeed $(P(t),Q)/(tL)$ is exponentially close to its static value tending to $1/24$ through time $c_*L$ by the boundary derivative and locality. At $T$ its magnitude is at most $C\sqrt L\,T^{\nu-1}$, small by the choice of $c_0$. Its dyadic difference has absolute value equal to the summand, by the current cocycle. Throughout this range $t^\nu\le L\le C_*t$ for large $T$.

Set $\lambda=\log L/\log t$, $\lambda_0=6-8\nu$. For a small fixed $\epsilon>0$, if $\lambda<\lambda_0-\epsilon$, use [the old estimate (6)](../push/area.md) directly. The summand in (5) is at most a logarithmic factor times
$$
 L^{1/6}t^{4\nu/3-1}=t^{(\lambda-\lambda_0)/6}\le t^{-\epsilon/6}.    \tag{6}
$$
Otherwise set $a=(\lambda-\lambda_0)/4+3\epsilon>0$, $Z=t^a$. Clip $P'$ to its part $P_{\rm lo}$ with $|P'|\le\sqrt L\,t^\nu Z$, and let $P_{\rm hi}=P'-P_{\rm lo}$. Both have second norm at most $C\sqrt L\,t^\nu$. The support projection of $P_{\rm hi}$ has trace $\le C Z^{-2}$.

For $1\le v\le L$ let $Q^{(v)}$ use forward averages of $v$ consecutive spins in both arguments. For any fixed even $p\ge4$ we have
$$
 \|\Delta_t Q^{(v)}\|_2\lesssim_{\log} L t^\nu/v,\qquad
 \|\Delta_t(Q-Q^{(v)})\|_p\le C_p\sqrt{Lv}.                      \tag{7}
$$
For the first inequality telescope the changes of the averaged spins on each side of each ordered pair. This gives at most $4|I|$ products of an averaged transfer of second norm at most $Ct^\nu/\sqrt v$ and an averaged spin at either endpoint. Spectral truncation of the latter at $C\sqrt{\log(2t)/v}$ gives (7) as in [the smoothing argument](../push/area.md). For the second inequality at time zero only $O(Lv)$ two-letter Pauli coefficients of bounded size occur per interval. They are supported near the diagonal or the interval ends. To see the moment estimate directly, a nonzero trace of an ordered product of $x,y$ Pauli letters requires even counts of **each** letter at each site. Its modulus is at most one. Taking absolute values of the coefficients therefore majorizes the even moment by that of the bilinear sum with independent Rademacher variables for every site and axis. Two applications of the scalar Khintchine bound and Minkowski give its $p$-norm at most $C_p$ times the coefficient Euclidean norm. The Khintchine estimate also follows by bounding the exponential moment by $\exp(\theta^2\sum c_i^2/2)$. Averaging the intervals and subtracting the common-time evolution costs a factor at most two.

Pair the smooth term with $P_{\rm hi}$ by Cauchy–Schwarz and insert its small support projection for the remaining term, using Hölder with exponents $2,p,2p/(p-2)$. Then
$$
 \frac{|(P_{\rm hi},\Delta_tQ)|}{tL}
 \lesssim_{\log,p} \sqrt L\,t^{2\nu-1}/v
       + t^{\nu-1}\sqrt v\, Z^{-(1-2/p)}.                        \tag{8}
$$
Take $v=\lceil\sqrt L\,t^{2\nu-1+\epsilon}\rceil$. For small $\epsilon$ this is at most $L$ uniformly in the range in question. The two exponents in (8) are $-\epsilon$ and
$(\lambda-\lambda_0)/4+\epsilon/2-a(1-2/p)=-5\epsilon/2+2a/p$. Take $p$ fixed and large enough to make both at most $-\epsilon$ up to constants. Clipping each summand of the area expansion separately would not give this tail estimate.

## 4. Bounding the low part

By [the interval identity (3)](../push/center/README.md), $\Delta_t Q$ is the difference of two length-$L$ averages of $A^z(t)$ plus products of boundary transfers and total segment spins at the two time endpoints. The endpoint products have second norm $\lesssim_{\log}\sqrt{Lt^\nu}$ by tracial Hölder. Fix $0<\delta<\nu$ and take $u$ the largest dyadic at most $t^\delta$. It is fixed for the **inner** expansion of this one dyadic difference.

Expand (2) from $u$ to $t$. There are $t/u$ time translates of the base term and at most $t/s$ of each $E(s)$ for dyadic $u\le s<t$, followed by $-F(t)$. Use (4) on the base and final terms. For each translated $E$ take the better of (3) paired in $L^2$ and in $L^1$ against the clipped probe. The normalized low part in (5) is at most a logarithmic factor times
$$
 t^{3\nu/2-1}
 +\frac{t^\nu u^{\nu-1/2}}{L}
 +\frac{t^\nu}{\sqrt L}
   \sum_{\substack{u\le s<t\\s\ {\rm dyadic}}}
   \min\{s^{\nu-1},Z s^{2\nu-1}/u\}.                             \tag{9}
$$
The last sum is bounded by $C_\nu(u/Z)^{(\nu-1)/\nu}$, by extending to all positive dyadic $s$ and splitting where $s^\nu=u/Z$. This is where one gains from placing a full average on each factor. The other powers in the large-time problem make it insufficient just to estimate the pointwise fourth moment of a single transfer.

Up to rounding and logarithms the last two powers of $t$ in (9) are
$$
 e_1=\nu-\lambda+(\nu-1/2)\delta,\qquad
 e_2=\nu-\lambda/2-\frac{1-\nu}{\nu}(\delta-a).
$$
Both are decreasing in $\lambda$, as $\partial_\lambda e_2=(1-3\nu)/(4\nu)<0$. At $\lambda=\lambda_0$ and $\epsilon=0$ the required open interval for $\delta$ is
$$
 \frac{\nu(\nu-\lambda_0/2)}{1-\nu}<\delta<
 \frac{\lambda_0-\nu}{\nu-1/2}.                                  \tag{10}
$$
Both endpoints lie in $(0,\nu)$ for the stated narrow range. The interval is nonempty exactly when $10\nu^3-29\nu^2+33\nu-12<0$ there. Choose an interior point, then choose $\epsilon$ sufficiently small to preserve the strict inequalities at $\lambda_0-\epsilon$. The cubic is strictly increasing, since its derivative has positive leading coefficient and negative discriminant. All of (6), (8), (9) now decay as powers uniformly for $t\ge c_*L/2$, contradicting (5). This proves (1).

## 5. Remaining gap to two thirds

At the limiting parameters the largest mixed contribution comes from $s$ near $t^{0.8328}$, while $u$ is near $t^{0.5473}$ and $L$ near $t^{0.7431}$. In particular $s$ is larger than the spatial averaging length. The cancellation in (2) is an identity for a **sum over scales**. It cannot be used to declare the connected covariance small at every scale separately. The unresolved part is the product of smoothed transfers in the regime where $s^\nu$ reaches $u$ and the two bounds in (3) meet. A uniform $s^{2+o(1)}$ bound for the signed triangular sum of the original connected part, as formulated in [the previous test](../push/area.md), would still give the desired $2/3$ exclusion.

## 6. Quantitative version at the root

There is a witness in **every sufficiently large dyadic power window**. With $h=\nu_c$, for dyadic $T$ large enough, some dyadic $t\in[T^{1/10},T]$ has
$$
 W(t)\ge t^h/\log t.                                             \tag{11}
$$
A strictly positive constant can of course be placed on the right if different units are used. Here are the logarithm details. Suppose the bound fails on the window. Put $H=\log T$, $L=\lfloor c_0 T^{2-2h}\rfloor$, $\lambda_0=6-8h$ and $\delta=(\lambda_0-h)/(h-1/2)$. On this window $1+W(s)\le C s^h/H$. Thus the fourth norm squared of a transfer is at most $Cs^h$ by [the earlier tail inequality](../push/area.md), and the probe's second norm is at most $C\sqrt L\,t^h/H$. The short-time overlap and (5) still hold.

For $\lambda<\lambda_0$ use the earlier spatial smoothing with $v$ comparable to $(Lt^{2h})^{1/3}$. The static error is $C\sqrt{Lv}$ and the smoothed error is at most $C (L/v)t^h/\sqrt H$ by spin truncation. This gives a normalized error $O(H^{-1} t^{(\lambda-\lambda_0)/6})$. For $\lambda\ge\lambda_0$ write $z=\lambda-\lambda_0$, take $u$ dyadic comparable to $t^\delta$, and set
$$
 v=\left\lceil\sqrt L\,t^{2h-1+z/16}\right\rceil,\qquad Z=t^{5z/16}.
$$
These obey $u\le L$, $v\le L$ for large $T$. All $s\ge u$ in the time expansion lie in the window since $(2-2h)\delta>1/10$. Clip at $\sqrt L\, t^h Z$ as before. The smooth high-probe error is at most $C H^{-3/2} t^{-z/16}$. For the band part of (7), take even $p\in[H,H+2]$. The bilinear Rademacher argument gives $C_p\le Cp$ by two scalar bounds of order $\sqrt p$. The projection has trace at most $CH^{-2}Z^{-2}$. Since $Z\le T$ the factor $(HZ)^{2/p}$ is bounded. Hence the band error is at most $C H^{-1}t^{-z/32}$.

For the base at $u$, the strip estimate for $F$ now costs $C H^{1/2}u^h\sqrt{u/L}$, since $W(u)$ saves $H^{-1}$ against the $H^{3/2}$ from tiling and spin truncation. For $A(u)$ at inner times $s\ge T^{1/10}$ the fourth-moment estimate saves the original logarithm. At earlier times use $W(s)\le C s$ by orthogonality of instantaneous currents. Their contribution, including the start of the doubling, is $O(u T^{1/20}H/\sqrt L)$, absorbed since $(2-2h)\delta(h-1/2)>1/20$. The total normalized base cost is therefore at most $C H^{-1/2} t^{-z}$. The endpoint products give a power-decaying error $O(t^{3h/2-1})$. Finally (3) gives $Cs^h$ and $Cs^{2h}/(H^2u)$ for the two norms. Including the probe, one can take a common $H^{-1}$ out of the minimum in (9). The remaining power is
$$
 h-\lambda/2-(1-h)(\delta-5z/16)/h
 =-\left(\tfrac12-\tfrac{5(1-h)}{16h}\right)z.
$$
The factor in parentheses is positive. All displayed terms with $t^{-cz}$ sum geometrically over dyadic $t$ with $z\ge0$, because $t^z=L/t^{\lambda_0}$. The same applies on the other side of the crossing to (6). The entire sum tends to zero, contradicting (5).

By the spectral comparison in [the preceding infrared note, §1](../push/infrared.md), at some $s\in[T^{-1},T^{-1/10}]$ and $|k|\le C s^h\log(1/s)$ this implies
$$
 D(k,s)\ge c\,s^{-(2h-1)}(\log(1/s))^{-2},\qquad
 2h-1=0.31422622355777\ldots .
$$
This concerns a momentum chosen with the frequency and does not fix the single-cut coefficient.
