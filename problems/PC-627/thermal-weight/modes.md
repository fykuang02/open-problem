# A common limiting density for the three directional responses

Fix one positive shape $J$ and use normalized Haar measure $dk$ on $[-\pi,\pi]^3$. At susceptibility level $s>1$ write $F_s=\widehat G_{b_J(s)}$, as in [Spectrum](spectrum.md), with $K_i=b_J(s)J_i$. For $i=1,2,3$ define
$$
 N_{i,s}(k)=F_s(k)-s\widehat P_{e_i}(k)
    =\frac{\partial_{K_i}(F_s(k)/s)}{\partial_{K_i}(1/s)} .
$$
In the quotient one differentiates at the given coupling vector before imposing a level constraint. By [Spectrum (1) and §2](spectrum.md) and [Domination (5)](domination.md) these densities are nonnegative. Each integrates to one since $G(0)=1$ and $P_{e_i}(0)=0$.

There is a probability density $F_c$ with Fourier coefficients $G_c(y)$, the critical free correlations at this shape. We prove
$$
 \boxed{\quad
 \|F_s-F_c\|_1+\max_i\|N_{i,s}-F_c\|_1
 \le C_J s^{-1/4}(1+\log s)^6 .
 \quad}                                                       \tag{1}
$$
This also applies to the thermal response $F_s-s\widehat L_s$, the mixture of the $N_{i,s}$ with weights $J_iA(e_i)/\mathcal A$. In particular the conditional laws' transforms can be large near zero frequency, but their contribution after multiplication by $s$ vanishes in $L^1$.

## 1. Two estimates at finite levels

It suffices to work at large $s$. Fix $i$ and abbreviate $R=s\widehat P_{e_i}$. The incident-edge comparison in [Folding §4](../signed-drift/folding.md) gives $A(e_i)\asymp_J\mathcal A\gtrsim_J s^{-1/2}$ by [Energy §2](energy.md). Consequently [Energy (4)](energy.md) gives
$$
 \sup_y sP_{e_i}(y)\le C_J s^{-1/4}.                           \tag{2}
$$
We also need good approximation of $R$ by a difference of two ordinary spectra. Let $F^+$ denote the spectrum after increasing $K_i$ alone by $h=s^{-12}$, with $s_i'=\partial_{K_i}\chi$ evaluated before the increase. Then
$$
 \left\|R-\frac{s}{h s_i'}(F^+-F_s)\right\|_\infty
 \le C_J s^{-3},\qquad \frac{s}{h s_i'}\le C_J s^{12}.           \tag{3}
$$
Indeed the change is bounded coordinatewise by increasing $\beta$ by $h/J_i$, which stays subcritical with susceptibility at most $2s$ by $\partial_\beta\chi\le 2(\sum_j J_j)\chi^2$ and divergence at the transition. On the segment, $|\partial_{K_i}^2 F|\le C_J s^9$ by the absolute third-cumulant sum in [Normals §2](../critical-comparison/normals.md). The Fourier factor at the free displacement has modulus one, and the maximal length there is at most $2s$ by [Domination §3](domination.md). Thus Taylor's formula gives (3) using $s_i'=2s^2A(e_i)$ and $\partial_{K_i}F=s_i'\widehat P_{e_i}$.

## 2. Approximation in one frequency at a time

For either spectrum in (3) hold two real frequencies fixed. As a function of the remaining frequency $q$, the spectrum has the form
$$
 \int_{[0,1)}\left(\frac1{1-te^{iq}}+\frac1{1-te^{-iq}}-1\right)d\mu(t),
 \qquad \mu\ge0,\quad \mu([0,1))\le 2s.                       \tag{4}
$$
To verify this, let $u_n$ be the transverse Fourier transform on the layer at distance $n$. The two Hankel forms $(u_{a+b+d})_{a,b\ge0}$, $d=0,1$, are positive semidefinite by reflecting a sum of plane waves in layers through a site or bond plane. Use matching growing transverse squares, divide by area and pass to the limit by summability as in [Thermal §1](../fixed-ratios/thermal.md). In the first form on finite sequences, the forward shift of the basis is symmetric and positive by the second form. It is contractive since $\|Tv\|^2\le\|v\|\|T^2v\|$ and the norms of all translates of each fixed $v$ are bounded by $\sqrt{2s}\|v\|_{\ell^1}$. Iterate before taking the quotient by null vectors and completing. The spectral measure of the zeroth basis vector gives $u_n=\int t^n d\mu$, with no atom at one since $u_n\to0$. Summing the absolutely convergent series proves (4).

At any $0<|q|\le\pi$ each integrand extends to the complex disk of radius $|q|/8$ about $q$ and is bounded there by $C/|q|$. In fact $|1-te^{\pm iq}|\ge |q|/\pi$ by minimizing over $0\le t\le1$, while moving within the disk changes the denominator by at most $e^{\pi/8}|q|/8<|q|/4$. Thus on the real interval of radius $|q|/16$ the Taylor polynomial of degree $m$ has uniform error at most $Cs\,2^{-m}/|q|$ for either spectrum. The estimate is independent of the other two real frequencies.

## 3. Passing from small coefficients to small integral

Here are details of the local averaging used to exploit this approximation. On $[-1,1]$ use $w(t)=2\sqrt{1-t^2}/\pi$ and the polynomials $U_j(\cos\theta)=\sin((j+1)\theta)/\sin\theta$. They have degree $j$ by the sine recurrence and are orthonormal for $w(t)dt$ by sine orthogonality. Extend by zero the kernel
$$
 B_m(t)=w(t)\sum_{j=0}^m U_j(0)U_j(t).
$$
Integration against $B_m$ evaluates every polynomial of degree at most $m$ at zero. Also $\|B_m\|_2^2\le C(m+1)$ by boundedness of $w$ and $|U_j(0)|\le1$. For $0<a\le\pi/32$ take the convolution of two copies of $a^{-1} B_m(t/a)dt$ on the circle, denoted by $\eta_a$. It still evaluates the polynomials at zero, has support in $[-2a,2a]$, total variation at most $C(m+1)$ and
$$
 \sum_{n\in\mathbb Z}|\widehat\eta_a(n)|\le C(m+1)/a
$$
by Parseval for the single copy.

At a point $k$ with all $|k_j|\ge s^{-1}$ choose $a_j=|k_j|/32$ and $m=\lceil 32\log_2 s\rceil$. Use the product of these three kernels to average around $k$, with radii fixed for this evaluation. By (2) the averaged $R$ has absolute value at most
$$
 \frac{C_J s^{-1/4}(m+1)^3}{|k_1 k_2 k_3|}.
$$
Its difference from $R(k)$ is at most $C_J(m+1)^3(s^{-3}+s^{14}2^{-m})$. Indeed (3) costs the first term, including the norms of the averaging kernels. For the difference quotient telescope the three averages one at a time. The current coordinate is still centered at $k_j$, regardless of shifts in the other coordinates, so §2 bounds its Taylor error by $Cs^2 2^{-m}$. Its polynomial part is reproduced exactly. Use the coefficient in (3) and multiply by at most three kernel norms. Periodic extension handles intervals crossing $\pm\pi$.

Integrating on this region costs at most $C_Js^{-1/4}(1+\log s)^6$. On the omitted slabs use $R\le F_s\le C_J/|k|^2$ by [Domination (5)](domination.md) and [Thermal §1](../fixed-ratios/thermal.md). Their integral of the positive part of $R$ is $O_J(s^{-1}(1+\log s))$ by integrating in the two transverse variables first. As $\int R=0$, this proves
$$
 \|R\|_1=2\int R_+\le C_Js^{-1/4}(1+\log s)^6 .                 \tag{5}
$$

Along the thermal ray $s\partial_s F_s$ is a convex combination of the three functions in (5). Integrating the bound in $ds/s$ proves $L^1$ convergence of $F_s$ with the stated rate. Its limit has the critical coefficients by [Energy (6)](energy.md), and (5) now gives (1).

## 4. Averaging with the original weight

Use $f_M(s)=s^2/(M^2+s^2)$, $W=\int f_M(\chi)\,d\beta$ over the disordered interval and $d\pi=f_M(\chi)\,d\beta/W$ as in [Kernel §5](../signed-drift/kernel.md). Denote the left side of (1) by $D_s$. Then
$$
 \mathbb E_\pi D_s
 \le C_J(M^2W)^{-1/6}(1+\log M)^6
 \le C'_J M^{-1/6}(1+\log M)^6,\qquad M\ge2.                  \tag{6}
$$
Indeed $c_J/M\le W\le C_J/\sqrt M$ and $d\pi=ds/[2W(M^2+s^2)\mathcal A]$ with $1/\mathcal A\le C_J\sqrt s$. Up to $S=(M^2W)^{2/3}$ the integral of (1) is at most $C_JS^{5/4}(1+\log S)^6/(M^2W)$. Above $S$ take the supremum of the bound in (1), which is $O_J(S^{-1/4}(1+\log S)^6)$ for large $M$. Bounded $M$ are covered by increasing the constant.

There is a corresponding estimate for the derivative along a smooth shape path $J(t)$, after retuning to level $s$. Write $\dot F_s$ for this derivative, $h_i=d\log J_i/dt$ and $\operatorname{osc}(h)=\max h_i-\min h_i$. At each instantaneous shape, for $j=0,1$,
$$
 \mathbb E_\pi \|s^{-j}\dot F_s\|_1
 \le \frac{C_J\operatorname{osc}(h)}{W}
      M^{-1/4-j}(1+\log M)^6 .                                 \tag{7}
$$
In [Spectrum §3](spectrum.md) the derivative of $F_s/s$ is $2b_J(s)\mathcal A$ times the covariance of $h_i$ with $s\widehat P_{e_i}$. Thus (5) bounds its norm by $C_J\mathcal A\operatorname{osc}(h)s^{-1/4}(1+\log s)^6$. Multiply by $s^{1-j}$ and integrate in $d\pi$. The factor $\mathcal A$ cancels, and scaling $s$ by $M$ gives (7) since $u^{3/4-j}(1+|\log u|)^6/(1+u^2)$ is integrable at both ends.

For $j=1$ the bound in (7) vanishes, even after normalization by $W$. For $j=0$ this bound alone does not imply convergence to zero. Also the limiting density in (1) may depend on $J$, and the directional normalization removed the size of $\partial_{K_i}(1/s)=-2A(e_i)$. These estimates leave comparison of the two thermal widths at different shapes open.
