# The fourth angular harmonic at opposite points

Retain $p=2\Delta\ge1$. Write $R=\rho_1\rho_2$, the rotation by $\pi$ about the third axis. We prove a strict sign using only (C) and radial positivity. In particular the sign does not use a conjectured first even scaling dimension or the size of any operator-product coefficient.

## 1. The response

For $x$ in the annulus $1/2<|x|<2$ off the third axis put
$$
 H_R(z,w,x)=|w|^{-p}S_4(z,x,Rx,\iota w),\qquad
 J_R(x)=\partial_{z_1}\partial_{z_2}\partial_{w_1}\partial_{w_2}
                              H_R(0,0,x).
$$
At $w=0$ the first expression is understood by smooth extension for small $z,w$. Indeed inversion centered at $4e_3$ removes infinity, changing the singular factor to $(1-8w_3+16|w|^2)^{-\Delta}$ by covariance. Smoothness follows from [Spectral §5](spectrum.md).

For $n=(\cos\phi,\sin\phi,0)$ we will show
$$
 J_R(n)= A+64c^2 B\, n_1^2 n_2^2,\qquad B>0.               \tag{1}
$$
Hence its $\cos(4\phi)$ coefficient is strictly negative. For the proof use the channel pairing $z$ with $n$ and $\iota w$ with $-n$. Define the three distance products
$$
 V=(1-2n\cdot z+|z|^2)(1+2n\cdot w+|w|^2),\quad
 W=(1+2n\cdot z+|z|^2)(1-2n\cdot w+|w|^2),\quad
 U=4(1-2z\cdot w+|z|^2|w|^2).
$$
The reduced correlator has cross ratios $V/U,W/U$, with base point $(1/4,1/4)$, corresponding to the real complex cross-ratio $1/2$. By [Spectral §5](spectrum.md) there is a finite positive measure $\mu$ in $(d,\ell)$ and a fixed $a\in(0,1)$ such that
$$
 H_R(z,w,n)= c^2 V^{-p/2}
     \int (r/a^2)^d P_\ell(C)\,d\mu(d,\ell),                  \tag{2}
$$
where
$$
 r=\frac{\sqrt V}{\sqrt U+\sqrt W+
                 \sqrt{(\sqrt U+\sqrt W)^2-V}},\qquad
 C=\frac{\sqrt U-\sqrt W}{\sqrt V}.
$$
These formulas follow from the parametrization by $4\zeta/(1+\zeta)^2$. Here $r=|\zeta|$ and $C=\operatorname{Re}\zeta/r$. Take $a^2>r_0=3-2\sqrt2$ so that the ratio $r/a^2$ remains less than one near the base point. The measure has unit vacuum mass at $(0,0)$ and support in $d\ge\ell$. The integral can be differentiated term by term at this collinear base point, as shown in Spectral. Only ordinary derivatives of the analytic summands are needed, with no assumption about a four-point function at complex positions.

All dependence on $n$ in a fourth derivative of (2) has degree at most four. Terms using a quadratic factor in $z,w$ have degree at most two in $n$. Since $J_R$ is invariant under coordinate reflections and swapping the first two axes, their total on this circle is constant. To retain the terms of degree four, put
$$
 X=2 n\cdot z,\quad Y=-2 n\cdot w,\qquad
 V=(1-X)(1-Y),\quad W=(1+X)(1+Y),\quad U=4.
$$
The only relevant Taylor coefficient is $[X^2Y^2]$. Its derivative multiplier is $64n_1^2 n_2^2$. This reduction is performed on each summand of (2), before integration.

## 2. Coefficient as a sum of squares

For a spectral pair $d,\ell$ write $L=\ell(\ell+1)$, $s=\sqrt2\,d-p$ and $b=s^2-s+p$. The coefficient in question satisfies
$$
 128[X^2Y^2] V^{-p/2}(r/r_0)^d P_\ell(C)
 = 2(b-L)^2+L^2+4(2p-1)L .                                   \tag{3}
$$
Here all functions on the left use the simplified $V,W,U$. For one derivation set $X=\sin \alpha$, $Y=\sin\beta$, $h=(\alpha+\beta)/2$, $k=(\alpha-\beta)/2$. The target coefficient is unchanged because there is no quadratic term in sine. Then
$$
 \sqrt V=\cos k-\sin h,\quad \sqrt W=\cos k+\sin h,\qquad
 C=1+\frac{2(1-\cos k)}{\cos k-\sin h}.
$$
In the logarithm of $r$ use $\log r=-\operatorname{arcosh}((2+\sqrt W)/\sqrt V)$. A direct Taylor rule avoiding inverse hyperbolic functions is to expand
$$
 r/r_0=(3+2\sqrt2)(\cos k-\sin h)/
 \big[2+\cos k+\sin h+2\sqrt{(1+\sin h)(1+\cos k)}\big].
$$
Keep degrees through four and use
$$
 P_\ell(C)=1+\tfrac L2(C-1)+\tfrac{L(L-2)}{16}(C-1)^2+O((C-1)^3).
$$
The coefficient of $\alpha^2\beta^2$ from any quartic equals $(3[h^4]-[h^2k^2]+3[k^4])/8$ on that quartic. Applying this rule to the three displayed Legendre terms multiplied by $(\cos k-\sin h)^{-p}(r/r_0)^d$, the results after multiplying by 128 are, respectively,
$$
 2b^2,\qquad L(-4s^2+4s+4p+2),\qquad 3L(L-2).
$$
Adding gives (3). An independent calculation in the quotient by $X^3,Y^3$ is included in [Checks](checks.md).

Since $p\ge1$, the right side is positive for $L>0$, and $b\ge p-1/4>0$ for $L=0$ as well. Integrating the coefficient against $(r_0/a^2)^d\,d\mu$ defines $B$. The vacuum alone gives
$$
 B\ge [X^2Y^2]\{(1-X)(1-Y)\}^{-p/2}=p^2(p+2)^2/64.
$$
This proves (1).

## 3. A test allowed by the folded variables

In cylindrical coordinates $(u,\phi,z_3)$ consider
$$
 f(x)=\eta(u,z_3)\cos(4\phi)\,k(\sin^2(4\phi)),
$$
where $k$ is smooth, nonnegative, positive somewhere and supported in $(0,1)$, and $\eta$ is a smooth nonnegative nonzero bump, even in $z_3$, supported sufficiently close to $(1,0)$. This test is compactly supported in the annulus away from both coordinate planes $x_1=0,x_2=0$. It is invariant under $\rho_1,\rho_2,\rho_3,\rho_{12}$ and changes sign under rotation by $\pi/4$ around $e_3$. The angular integral of the constant term in (1) against its angular factor is zero by that rotation. The nonconstant term gives $-8c^2 B\int_0^{2\pi}\cos^2(4\phi)\,k(\sin^2(4\phi))\,d\phi<0$. Continuity and localization in $u,z_3$ give
$$
 \int f(x) J_R(x)\,dx<0 .                                     \tag{4}
$$
Unlike a test on just one of the two opposite pairs, this test uses both opposite pairs of each folded orbit with equal weight.
