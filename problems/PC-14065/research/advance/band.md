# A necessary concentration of the connected four-point spectrum

[Earlier lower bound](../further/bound.md) · [Interval identity](../push/center/README.md) · [Checks](check.py)

The argument eliminates the static sector and restricts the exceptional scales in the spectral sense. It does not bound the absolute equal-time sum or establish the absence of the remaining concentration.

## Statement

Use $H=\sum_i S_i\cdot S_{i+1}$, $S_i^a=\sigma_i^a/2$, product trace $\omega$, translation $\tau_x$, $U_t=e^{it\mathcal L}$ and $B_i(s)=\int_0^s U_v J_i\,dv$ for $J_i=S_i\times S_{i+1}$. Write
$$
 R(s)^2=\sum_x|\omega(B_0^z(s) B_x^z(s))|,\qquad K_i(s)=(U_s B_i(s))\times B_i(s).
$$
Use Jordan cross products with $(A\times B)^z=A^x\circ B^y-A^y\circ B^x$, $A\circ B=(AB+BA)/2$. Let $\Sigma_s$ be the joint spectral measure of $K_0^z(s)$ for the commuting translation and evolution groups. Its Fourier transform is $\omega(K_0^z(s)\tau_x U_v K_0^z(s))$. The momentum is $k\in[-\pi,\pi)$ and $\xi$ is conjugate to a shift of the **entire pair of time intervals**. Subtracting Wick pairings gives $\Sigma_s^{\rm conn}$ as detailed below. Write
$$
 \Phi_L(k)=L^{-1}\left|\sum_{j=0}^{L-1}e^{ikj}\right|^2,\quad
 \mathcal B_\epsilon(L,t)=\{L^{-1-\epsilon}<|k|<L^{-1+\epsilon},
                    \ 1/4\le t|\xi|\le2\}.
$$

Suppose $R(t)\le Ct^\nu$ for $t\ge1$ with $\nu_c\le\nu<2/3$, where $\nu_c=0.6571131117\ldots$ is the [previous cubic root](../further/bound.md). For any sufficiently small fixed $\epsilon>0$ and every sufficiently large dyadic $T$ take $L=\lfloor c_0 T^{2-2\nu}\rfloor$ for sufficiently small fixed $c_0>0$. There exist dyadic $1<s<t\le T$ satisfying
$$
 \int_{\mathcal B_\epsilon(L,t)}\Phi_L(k)\,d\Sigma_s^{\rm conn}(k,\xi)
 \ge c_\epsilon s^2 (L/t^\nu)^2 (\log T)^{-4}.                    \tag{1}
$$
For $\lambda=\log L/\log t$ and $\beta=\log s/\log t$, the same witnesses satisfy
$$
 6-8\nu-o(1)\le\lambda\le\frac{\nu}{3/2-\nu}+o(1),\qquad
 \frac{\lambda-\nu}{\nu-1/2}-o(1)
 \le\beta\le\frac{\nu-\lambda/2}{1-\nu}+o(1).                      \tag{2}
$$
Errors are $O_\epsilon(\log\log T/\log T)$. Thus $s$ grows as a power of $t$ but $s/t$ goes to zero as a power. Also $L/t^\nu\ge t^{6-9\nu-o(1)}$. Both $|\xi|/|k|$ and $s|\xi|$ tend to zero by powers for small enough $\epsilon$. A signed bound $s^2 t^{o(1)}$ on these bands alone would exclude every slower power for the absolute envelope.

## A probe with both frequencies selected

Average $Q^z_{(a,b]}=\sum_{a<i<j\le b}(S_i\times S_j)^z$ over independent uniform endpoints $-L+1\le a\le0$, $L\le b\le 2L-1$, calling the result $Q$. Then $\|Q\|_2\le CL$. For nonnegative smooth $g$ of integral one supported in $(1/3,2/3)$ let
$$
 P=(1-\tau_{4L})^m\sum_i g(i/L)J_i^z
$$
with large fixed integer $m$ depending on $\epsilon$. The extra copies have no static overlap with $Q$. Each copy is separated from every possible boundary by at least $cL$. By the derivative and finite-speed argument in [the interval proof](../push/center/README.md),
$(P,U_v Q)/L=1/8+o(1)$ for $|v|\le c_*L$.
The shifted copies lie outside the interval, where the same localization gives exponentially small overlap. The normalization uses $\omega((J_i^z)^2)=1/8$.

Take a smooth even $\phi$ equal to one for $|y|\le1/2$ and zero for $|y|\ge2$. Set $d(t)=(P,\phi(t\mathcal L)Q)/L$. At the largest dyadic $t_0\le L^{9/10}$, $d(t_0)\to1/8$ by Fourier inversion. The Schwartz tail beyond $c_*L/t_0$ beats the crude $O_m(\sqrt L)$ bound on the normalized overlap.

Put $P_v=\int_0^v U_wP\,dw$. The assumed bound gives $\|P_v\|_2\le C_m\sqrt L(1+|v|)^\nu$ by expanding its squared norm and using Cauchy–Schwarz on spatial coefficient shifts. For negative $v$ use the cocycle. Integration by parts against the Schwartz kernel gives $\|\phi(T\mathcal L)P\|_2\le C_m\sqrt L\,T^{\nu-1}$. Taking $c_0$ small ensures $|d(T)|\le1/32$. At least one dyadic $t_0\le t<T$ has $|d(2t)-d(t)|\ge c/\log T$.

The multiplier $\phi(2y)-\phi(y)$ is supported at $1/4\le|y|\le2$. There both $|(e^{iy}-1)/(iy)|$ and $|e^{iy}-1|$ are bounded below. Moreover the spatial Fourier amplitude of $P$ is bounded by
$$
 C_{m,N}L\min(1,(L|k|)^m)(1+L|k|)^{-N}
$$
by repeated differences of the sampled smooth function. Instantaneous currents on distinct bonds are orthogonal, so Parseval bounds the norm of $P$ outside the stated spatial band by $O(L^{-3})$ on taking $m,N$ sufficiently large at fixed $\epsilon$. This part of $d$ is negligible. For $\Pi$ the joint spectral projection onto $\mathcal B_\epsilon(L,t)$ use $C\|P_t\|_2/t$ for the first vector and $C\|\Pi(U_t-1)Q\|_2$ for the second. Thus
$$
 c/\log T\le C_m t^{\nu-1}L^{-1/2}\|\Pi(U_t-1)Q\|_2.              \tag{3}
$$

Here $t^\nu\le L$ eventually and $L\le C t^{10/9}$. The smoothing bound $\|(U_t-1)Q\|_2\lesssim_{\log} L^{2/3}t^{\nu/3}$ continues to hold. Indeed [its proof](../push/area.md) only uses $L\le C t$ to absorb spin tails after clipping at $C\sqrt{\log(2t)/v}$ for smoothing length $v$. Any fixed polynomial range is allowed by enlarging the clipping constant. This gives the lower bound on $\lambda$ in (2).

By [the interval identity](../push/center/README.md), the boundary products have second norm at most $C\sqrt{Lt^\nu\log(2t)}$. They are negligible in (3) since $3\nu/2-1<0$. The remaining terms are the difference of two translates of a length-$L$ average of $A_i^z(t)$ where
$$
 A_i(t)=\int_0^t [(U_v J_i)\times B_i(v)+U_v(S_i+S_{i+1})/2]\,dv,\qquad
 A_i(2s)=(1+U_s)A_i(s)+K_i(s).
$$
The projection commutes with the spatial and temporal translates. The base at time one costs $O(t/\sqrt L)$ before normalization by localization, negligible since $\lambda\ge6-8\nu-o(1)>\nu$. Each dyadic $s<t$ contributes at most $t/s$ translates. Another pigeonhole step gives
$$
 L\|\Pi[K^z(s)]^L\|_2^2\ge c s^2(L/t^\nu)^2(\log T)^{-4},         \tag{4}
$$
where brackets denote a length-$L$ average. The left side equals the integral in (1) with the full measure. [The fourth moment and propagation bounds](../push/area.md) bound this side by $C\min(s,L)s^{2\nu}\log^2(2s)$. Using both estimates yields $\nu-\lambda+(\nu-1/2)\beta\ge-o(1)$ and $\nu-\lambda/2-(1-\nu)\beta\ge-o(1)$. Combining gives (2).

## Removal of disconnected pairings after filtering

The covariance matrix of the joint family of all translated, evolved transfer components is real symmetric by traciality and positive semidefinite. Form a classical centered Gaussian family with this covariance. Its analogous cross product has zero mean by rotation symmetry. Its covariance equals the sum of disconnected pairings of the ordered traces defining the quantum covariance, since two-factor traces are symmetric and the internal pairings vanish. The Gaussian covariance thus has a nonnegative joint spectral measure $\Sigma_s^{\rm pair}$. This constructs the subtraction rigorously without assuming that the quantum field is Gaussian.

Weighting the pair measure by $\Phi_L$ and restricting to any band costs at most the weight over the entire spectrum. The latter is an equal-time variance. For $D=B(s)$ or $U_sB(s)$ each component has the same spatial spectral density $g$, of integral $V(s)$ with respect to $dk/(2\pi)$ and supremum at most $R(s)^2$. Each mixed spectrum has modulus bounded by $g$ by positivity. Parseval bounds the squared spatial sum of each covariance by $R(s)^2 V(s)\le Cs^{3\nu}$ since $V(s)\le C(1+R(s))$ by [the transfer estimate](../push/area.md). Cauchy–Schwarz on the two factors of each pairing therefore bounds the total weighted pair measure by $Cs^{3\nu}$. This is negligible in (4) as $3\nu<2$ and $\lambda>\nu$ with a fixed margin. Subtracting proves (1).

## Quantitative decorrelation criterion

There is a useful trade-off if a dynamical argument bounds the left side of (1) above on the scales (2) by
$$
 C_\epsilon t^{o(1)}s^{2\nu}\min(s,L)(s/t)^\theta,
 \qquad 0\le\theta\le2/3 .                                       \tag{5}
$$
Here the power loss must tend to zero for the selected fixed spatial band, or be made arbitrarily small by narrowing the band before taking $T$ large. Equation (5) at $\theta=0$ follows unconditionally under the putative slower envelope. For $\theta>0$ this is an additional condition on the frequency distribution, not a consequence of finite propagation.

Comparison with (1) gives
$$
 0\le\min\{\nu-\lambda+(\nu-1/2)\beta,\
              \nu-\lambda/2+(\nu-1)\beta\}
              +\theta(\beta-1)/2+o(1).
$$
The two branches increase and decrease, respectively, meeting at $\beta=\lambda$. Their minimum is largest there because $\nu<2/3$ and $\theta\le2/3$. The resulting bound is decreasing in $\lambda$. Substitute its smallest possible value $6-8\nu-o(1)$ to get the necessary inequality
$$
 16\nu^2+(8\theta-38)\nu+18-5\theta\le0.                          \tag{6}
$$
The smaller root for $\theta=1/2$ is $0.6623047351\ldots$. For $\theta=2/3$ the roots are $2/3$ and $11/8$, excluding the whole slower range. This quantifies the temporal gain that could substitute for an estimate of all spatial tails at all frequencies.

For example, a sufficient condition at $\theta=2/3$ is the following regularity of the **full** spectral measure, even without subtracting the pairings. Restrict momentum to the band above, weight by $\Phi_L$, push the frequency forward to $y=s\xi$, and divide the measure by $s^{2\nu}\min(s,L)$. If its restriction to the two intervals $s/(4t)\le |y|\le2s/t$ has a density whose $L^3(dy)$ norm is at most $t^{o(1)}$, Hölder gives (5). One can also use a weak $L^3$ bound by integrating the distribution function. No such density has been proved for the physical chain. Atoms at $y=0$ are immaterial here.

## What can be removed using only the box width

One can dispense with the absolute sum in a substantial part of the range. Write $b_j(s)=\omega(B_0^z(s)B_j^z(s))$ and $W(s)=\sup_{r\ge1}\sqrt r\|[B^z(s)]^r\|_2$. Assume only $W(s)\le Cs^\nu$ at dyadic times. This extends to real times above one by binary decomposition, the cocycle and $W(v)\le |v|/\sqrt8$ on the unit remainder. All estimates through (4) still hold. In particular the smooth spatial probe is a superposition of boxes of length at most $L$ with bounded total coefficient by summation by parts, followed by a fixed finite difference. The spin smoothing and fourth moment estimates use only $W$.

There are two ways to finish the subtraction.

* If $\sum_j |b_j(s)|^2\le s^{2+o(1)}$ at dyadic times, (1) holds throughout $\nu_c\le\nu<2/3$. Indeed the squared spatial sum of every mixed covariance is at most this sum by the pointwise spectral matrix inequality and Parseval. This criterion admits larger absolute spatial sums.
* Without any additional hypothesis on the two-point profile, (1) still holds for
$$
 \nu_c\le\nu<\nu_{\rm pair}=\frac{71-\sqrt{817}}{64}
                  =0.662762314751\ldots .                          \tag{7}
$$
This is the range where a **necessary connected spectral concentration** has been proved using $W$ alone. It is not an unconditional bound on the width exponent.

Here is the second argument. Uniformly for $s,L\ge1$ under the box hypothesis,
$$
 \int \Phi_L\,d\Sigma_s^{\rm pair}
 \ \le\ C s^{8\nu/3}\min(s,L)^{1/3}.                           \tag{8}
$$
The spatial spectral density $g_s$ of $B^z(s)$ is nonnegative. For $0<q\le1$ it obeys
$$
 \int_{|k|\le q} g_s(k)\,\frac{dk}{2\pi}\le C s^{2\nu} q,\qquad
 4\sin^2(k/2)g_s(k)\le 4\chi .
$$
The first inequality uses $\Phi_r\ge c r$ there with $r=\lfloor1/q\rfloor$, the second uses $B_{i-1}-B_i=(U_s-1)S_i$ and the static spin spectrum. These give
$$
 \int_{|k|>q}g_s(k)^2\,\frac{dk}{2\pi}\le C s^{2\nu}/q
$$
by splitting into doubling shells, also using $\int g_s=V(s)\le Cs^\nu$ for the part away from zero.

Let $h_j$ denote any covariance sequence between transfer components at the two times entering the pairings, including equal times. Its density in modulus is at most $g_s$. For $d=\min(L,s)$, only $O(d)$ sites need be counted in the sum of its squares with triangular weights. If $s<L$ truncate at $C_*s$ with exponentially small error by localization, and if $L\le s$ the weights already do this. Split its spectrum at $q$. The low part at each site is at most $Cs^{2\nu}q$, and the high part costs at most $Cs^{2\nu}/q$ in squared norm over all sites. Thus the weighted squared sum is at most
$$
 C(d s^{4\nu}q^2+s^{2\nu}/q).
$$
Take $q=(d s^{2\nu})^{-1/3}$ and apply Cauchy–Schwarz to every pairing. This proves (8) without an assumption of frequency smoothness. Positivity allows restriction to the joint band.

Relative to the right side of (4), the exponent in (8), up to logarithms, is
$$
 2\nu-2\lambda+(8\nu/3-2)\beta+\min(\beta,\lambda)/3 .
$$
It is maximized at $\beta=\lambda$ since $5/8<\nu<2/3$, and is then decreasing in $\lambda$. At $6-8\nu$ it becomes $-2(32\nu^2-71\nu+33)/3$, strictly negative in (7). This completes the subtraction.

For example, the conditional gain at $\theta=1/2$ from (6) now applies to $W$ alone, since its smaller root is below (7). For the full target at $\theta=2/3$, the extra square-sum test in the first bullet would suffice along with (5). If (5) is known instead for the **full** nonnegative measure, (4) suffices for every $\nu<2/3$ in the unresolved range, with no subtraction or square-sum test.
