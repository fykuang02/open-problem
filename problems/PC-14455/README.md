# PC-14455 · Three ray switches and exact zeros of the regulated XX-chain front

**Partial result.** For the homogeneous spin-$1/2$ XX chain at every fixed $\beta>0$, take Pauli $Z$ at both sites. We compute the leading edge of the actual symmetrically regulated four-point function relative to its separated value. There is an Airy edge, two distinct thermal crossovers with normal distribution profiles, and a third switch beyond which the sign alternates with lattice parity. On the third switching ray the absolute logarithmic rate fails to exist for real times and lattice positions $\lfloor vt\rfloor$ because the deviation has infinitely many exact zeros.

[The card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014455/) also asks about positive commutator squares and the chaos bound. [Denis Titov, #3864](https://github.com/OpenRSI-Foundation/physics-commons/issues/3864), [comparison theorem](https://github.com/DTitovAI/physics-commons-research/blob/364d84c0b76ae9286383a60777f6a7f7852aa91b/pc-14455-thermal-front/proof.md) and [ray calculation §§B–C](https://github.com/DTitovAI/physics-commons-research/blob/364d84c0b76ae9286383a60777f6a7f7852aa91b/pc-14455-thermal-front/front.md), already obtained the positive-square rate and one thermal switch for a positive time-convolution term. For the actual four-point deviation he gave an exponential bound and a separate spectator construction. Here centering the occupation probes ($Z=1-2n$) enables a two-factor calculation of the actual signed deviation without spectators. The rates of the positive squares are unchanged by this centering.

Related background includes [Xu and Swingle](https://arxiv.org/abs/1802.00801), [Sahu and Swingle](https://arxiv.org/abs/2005.10814), [XY-chain OTOCs](https://arxiv.org/abs/1901.09327), [thermal convolution](https://arxiv.org/abs/2110.03497) and [Maldacena, Shenker and Stanford](https://arxiv.org/abs/1503.01409). We do not assume a chaotic regime.

## Observable and rates

Work in the thermodynamic limit of open chains, with both probes in the bulk. Use the gauge
$$
H=\tfrac12\sum_j(Y_jX_{j+1}-X_jY_{j+1}).
$$
A successive quarter-turn of the transverse axes from site to site maps this to XX hopping of magnitude one and leaves $Z$ fixed. Put $W=Z_0$, $V=Z_x$, $y=\rho_\beta^{1/4}$ and
$$
F=\operatorname{Tr}(y W(t)y V y W(t)y V),\qquad
F_d=\operatorname{Tr}(y^2 W y^2 W)\operatorname{Tr}(y^2 V y^2 V),\qquad \Delta=F_d-F .
$$
For $v>2$ write
$$
a=\frac{\pi}{2\beta},\quad \mu_j=\operatorname{arsinh}(ja),\quad
v_j=2\cosh\mu_j\quad(j=1,3),\qquad
v_c=\frac{8a}{\mu_3-\mu_1},
$$
$$
A(v)=v\operatorname{arcosh}(v/2)-\sqrt{v^2-4},\quad
P_j(v)=v\mu_j-2ja,\qquad B_1(v)=v\mu_1+2a.
$$
Then $2<v_1<v_3<v_c$. At $x=\lfloor vt\rfloor$ the rate $-\lim t^{-1}\log|\Delta|$ equals
$$
J(v)=
\begin{cases}
2A(v),&2<v\le v_1,\\
P_1(v)+A(v),&v_1<v\le v_3,\\
P_1(v)+P_3(v),&v_3<v<v_c,\\
2v\mu_1,&v>v_c.
\end{cases}
\tag{1}
$$
The eventual sign is positive below $v_c$ and $(-1)^x$ above it. At $v_c$ the liminf is $2v_c\mu_1$ and the limsup is infinite. The front onset $2A(2+u)\sim4u^{3/2}/3$ has the usual free exponent $p=1/2$.

## Two real Fourier kernels

Introduce Majoranas $c_j=Z_{<j}X_j$, $b_j=Z_{<j}Y_j$ in finite open volume. Then $Z_j=-ic_jb_j$ and
$$
H=(i/2)\sum_j(c_j c_{j+1}+b_j b_{j+1}).
$$
The two lists have identical contractions and no mixed ones. Each obeys $\dot c_j=c_{j+1}-c_{j-1}$. For real time $t$ and imaginary separation $0\le\tau\le\beta$ the ordered contraction is
$$
\langle c_0(t-i\tau)c_x\rangle_\beta
=\int_{-\pi}^{\pi}\frac{dk}{2\pi}
 e^{i(kx-2t\sin k)}\frac{e^{(\beta-2\tau)\sin k}}{\cosh(\beta\sin k)} .
\tag{2}
$$
Indeed for the real antisymmetric evolution matrix $K$ the finite contraction matrix is $e^{-(\tau+it)iK}2/(1+e^{-\beta iK})$. Diagonalizing the real skew matrix into two-Majorana blocks gives this formula by the two occupations of each complex mode. Equivalently, a mode with frequency $\omega$ evolves as $e^{-i\omega t}$, and moving it through the thermal trace gives the weight $2/(1+e^{-\beta\omega})$ by its anticommutator. The same cyclic movement through a product gives Wick pairing by induction, with alternating signs from anticommuting past successive factors. The finite matrices have uniformly bounded spectra and the kernels at fixed $t,\tau$ are continuous functions thereof. Uniform polynomial approximation reduces the bulk limit to finite walks, giving (2) by Fourier transformation before taking large $t$.

Let $C$ denote (2) at $\tau=\beta/4$ and let $d>0$ be its value at $t=x=0$, $\tau=\beta/2$. For the four ordered insertions of a single list, pairings $12,34$ both give $C$, pairings $14,23$ give $\bar C$ by reversing momentum or interchanging the sites, and $13,24$ give $d$. Grouping the two lists for four $Z$'s requires six sign changes. Thus
$$
F=(2\operatorname{Re}C^2-d^2)^2,\qquad F_d=d^4,\qquad
\Delta=4R(d^2-R),\quad R=\operatorname{Re}(C^2).
$$
Here $F_d$ follows by the corresponding two-insertion contraction. Crucially, $R$ factors into two **real** kernels,
$$
R=G_+G_-,\qquad
G_\pm=\operatorname{Re}C\pm\operatorname{Im}C
=\int_{-\pi}^{\pi}\frac{dk}{2\pi}e^{i(kx-2t\sin k)}w_\pm(k),
\quad
w_\pm(k)=\frac1{\cosh z\ \pm i\sinh z},\quad z=\tfrac\beta2\sin k .
\tag{3}
$$
In fact conjugating $C$ and reversing $k$ replaces $e^z$ by $e^{-z}$. Multiplication by the opposite denominator then uses $\cosh^2 z+\sinh^2 z=\cosh(2z)$. In particular the square of the leading complex residue alone would miss a cancellation.

## Contours and switches

In the upper $k$ half-plane the first forward pole of $w_+$ is $i\mu_1$, and that of $w_-$ is $i\mu_3$. The first backward poles, at real part $\pi$ modulo $2\pi$, occur in reverse order, at heights $\mu_3,\mu_1$. This follows by solving $\cosh z\pm i\sinh z=0$ for imaginary $z$ and using $\operatorname{Re}\sin k=0$. There are no others below $\mu_5=\operatorname{arsinh}(5a)$. A shift upwards across the forward poles contributes
$$
D_j e^{-x\mu_j+2jat},\qquad D_j=\frac{\sqrt2}{\beta\cosh\mu_j}\quad (j=1,3),
$$
and crossing the backward pole of $w_-$ contributes $(-1)^x D_1 e^{-x\mu_1-2at}$. Differentiate the denominators in (3) to get these constants including the contour factor $i$. The backward pole of $w_+$ has magnitude $D_3e^{-x\mu_3-6at}$. Use a period with endpoints away from both real parts, so the vertical sides cancel for integer $x$.

For a fixed ray write $u=x/t$ and $\alpha=\operatorname{arcosh}(u/2)$. Away from the pole heights, on the line $\operatorname{Im}k=\alpha$ the integral remaining after residues is
$$
\frac{w_\pm(i\alpha)}{\sqrt{4\pi t\sinh\alpha}}\,e^{-t A(u)}(1+o(1)).
\tag{4}
$$
Indeed the maximum modulus occurs at zero real part and the relative modulus thereabouts is $\exp[-2t\sinh\alpha(1-\cos\operatorname{Re} k)]$. The linear phase vanishes and the remaining cubic phase is negligible on the Gaussian scale, so dominated convergence gives (4). The forward saddle multiplier is positive before the first forward pole of the corresponding kernel.

For $2<v<v_1$ both saddles contribute directly. Between $v_1,v_3$, $G_+$ is led by $P_1$ since $A(v)>P_1(v)$ by strict convexity and tangency. The backward pole term of $G_-$ is smaller than its saddle throughout this interval. Indeed $A(v)-B_1(v)$ increases there, and at $v_3$ it equals $v_3(\mu_3-\mu_1)-8a<0$ because
$$
\cosh\mu_3(\mu_3-\mu_1)=
a\int_1^3\frac{\sqrt{1+9a^2}}{\sqrt{1+a^2s^2}}\,ds
\le3a\log3<4a .
$$
This also proves the asserted ordering of the switches.

For fixed $v>v_3$ shift to any height $h$ strictly between $\mu_3$ and $\min(\alpha,\mu_5)$, fixed for all large $t$. The residual integral is $O(e^{-xh+2t\sinh h})$ with rate strictly greater than $P_3(v)$ because $v h-2\sinh h$ increases up to the saddle. The leading term of $G_+$ is always the first forward residue here. In $G_-$ one must compare
$$
D_3 e^{-x\mu_3+6at}+(-1)^xD_1e^{-x\mu_1-2at}.
\tag{5}
$$
The rates coincide precisely at $v_c$. These estimates prove (1) away from switching rays since $R\to0$.

At $v=v_c$ put $t=(x+\delta)/v_c$ with $0\le\delta<1$. For odd $x$, dividing (5) and its exponentially smaller error by $D_1 e^{-x\mu_1-2at}$ gives
$$
e^{(\delta-\delta_0)(\mu_3-\mu_1)}-1+o(1),\qquad
\delta_0=\frac{\log(\cosh\mu_3/\cosh\mu_1)}{\mu_3-\mu_1}\in(0,1).
$$
The strict inclusion follows by the derivative $\tanh$. The error is uniform for bounded offsets. Two fixed offsets straddling $\delta_0$ have opposite signs for every sufficiently large odd $x$. By continuity at fixed $x$ an exact zero occurs between them with $\lfloor v_ct\rfloor=x$. For even $x$ the two terms reinforce. The absolute upper estimate from (5) and the even subsequence prove the liminf assertion.

## Transition profiles

For $j=1$ use $G_+$, for $j=3$ use $G_-$. In the window $\xi=(x-v_jt)/\sqrt t$ bounded, that kernel is
$$
D_j e^{-x\mu_j+2jat}
\left[\Phi\!\left(\xi/\sqrt{2ja}\right)+o(1)\right]
\tag{6}
$$
where $\Phi$ is the standard normal CDF. Move to $\operatorname{Im}k=\mu_j-t^{-1/2}$. Any previously crossed backward term is exponentially smaller by the strict comparisons above. With $k=i\mu_j+z/\sqrt t$ the exponent after removing the displayed exponential is $-ja z^2+i\xi z+o(1)$ on compact sets. The multiplier times $dk$ tends to $-iD_j\,dz/z$. The shifted contour has a Gaussian bound in $\operatorname{Re}z$ near the forward pole, uniform for bounded $\xi$, since the line stays one scaled unit below it. Away from there the phase gives exponential suppression even allowing $O(\sqrt t)$ growth near backward poles. Thus the normalized integral tends to
$$
\int_{\mathbb R-i}\frac{-i}{2\pi z}e^{-ja z^2+i\xi z}\,dz.
$$
Its derivative in $\xi$ is the centered Gaussian density of variance $2ja$ by shifting to the real line. Its limit at $-\infty$ is zero by the factor $e^\xi$ on this contour. This proves (6), including the half coefficient at a switching ray. At $v_1$ the other kernel has a regular forward saddle, giving (4) on the same displaced contour by the shifted Gaussian integral. At $v_3$ the other kernel already has its dominant residue. This completes the endpoint cases of (1).

At the physical edge, for bounded $\zeta=(x-2t)/t^{1/3}$ both multipliers satisfy $w_\pm(0)=1$, so
$$
t^{2/3}\Delta=4d^2\,\operatorname{Ai}(\zeta)^2+o(1).
$$
Indeed $k=y/t^{1/3}$ gives phase $y^3/3+\zeta y+o(1)$ on compact sets. Outside $|k|\le L t^{-1/3}$ for sufficiently large $L$, integration by parts on each side uses monotonicity of $x-2t\cos k$ and its lower bound of order $L^2t^{1/3}$, with bounded smooth multipliers. The resulting scaled tail is $O(L^{-2})$, yielding the Airy integral uniformly.

## What the slope test constrains

For the positive squares the rate from #3864 is $2A(v)$, and the positive convolution has rate $2P_1(v)$ past $v_1$. In contrast, on the actual second branch $vJ'-J=2a+\sqrt{v^2-4}>4a=2\pi/\beta$, and on the third it is $8a$. This statement is about the differentiable *rate*. It also compares finite time ratios at a common site by taking two nearby rays. It does not interchange a time derivative with an asymptotic limit. A uniform logarithmic slope bound with negligible relative error on such intervals would force $|vJ'-J|\le 2\pi/\beta$, by integrating it at fixed site. Thus one cannot assume that bound on the entire exponentially small signed deficit in this free model. This has no conflict with the chaos theorem under its separate factorization and accuracy hypotheses, and gives no generic chaotic exponent.

## Reproduction

For (6) the script also samples a displaced contour within 24 scaled units of the forward saddle at $t=10^6$. The two switch profiles are evaluated at three offsets each.

Run **python -I -B -X utf8 check.py** with NumPy and mpmath for [output.txt](output.txt). It compares direct spin traces to the finite Majorana expression and independently evaluates the real-axis integral on two grids at high precision on both sides of the predicted odd-site zero. The quadratures provide checks, not certified enclosures.
