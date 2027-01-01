# A single peak for a narrow uphill branch at bounded heights

Partial result for [PC-91246](https://github.com/OpenRSI-Foundation/physics-commons/issues/11147). The [proposal by Zhang and Cui](https://github.com/DelicateNorman/flashing-ratchet-resonance/blob/b745916a45cb8220228d1ee2c61c942a67aa082b/proof.md) gives endpoint laws and uniqueness of the global maximizer in two large-height limits. We use its stationary equations and adapt its fast-switching estimates. [Sun, #12148](https://github.com/OpenRSI-Foundation/physics-commons/issues/12148) addresses weak potentials at fixed shape and gives the constant $15/4$ in the narrow-branch limit of the leading weak-potential peak. Here the height can be any fixed positive number, and the estimates are uniform down to zero height.

## Statement

Use period one and unit diffusivity. The ON potential rises linearly from $0$ to $H$ along $[0,a]$ and falls linearly to $0$ along $[a,1]$, where $0<a<1/2$ and $b=1-a$. The OFF potential is zero. Both switching rates are $f$. Write $J$ for the signed stationary velocity in the positive coordinate direction, $j=2J$, and put

$$
L=\coth(H/2)-2/H,\qquad \mu=\tanh(H/4)+4/H .
$$

**Theorem.** For each finite $M>0$ there is $a_0(M)>0$ such that if $0<H\le M$ and $0<a<a_0(M)$, then $J$ has precisely one critical point $f_*$ on $(0,\infty)$. It is a nondegenerate maximum, with strictly positive derivative before it and strictly negative derivative after it. Uniformly in these heights,

$$
a f_*=\frac{5H}{8L}+O_M(\sqrt a),\qquad
2J(f_*)=H-\frac4\mu-\frac{4\sqrt{5HL}}{\mu^2}\sqrt a+O_M(H^3 a).
$$

In particular the limiting coefficient in $a f_*$ tends to $15/4$ as $H\downarrow0$. All thresholds here are existential. The proof does not cover heights tending to infinity with $a^{-1}$.

## 1. Matching in two variables

Let $u,v$ be the ON and OFF conditional densities with unit integral. With $V$ the ON potential, the stationary equations, as in the proposal, are

$$
u'=-V'u-v'-j,\qquad v''=f(v-u).
$$

The three functions $u,v,v'$ are continuous and periodic. For $f>0$ impose just $\int(u+v)=2$, since the last equation enforces equality of the integrals. Uniqueness for fixed positive parameters follows for example from the stationary uniqueness argument in the proposal.

Use

$$
t=\sqrt{2f},\quad r=at,\quad \delta=\frac{1}{bt},\quad
a=\frac{r\delta}{1+r\delta},\quad b=\frac{1}{1+r\delta}.
$$

**Regularity claim.** The function $j(r,\delta,H)$ is smooth on a neighborhood relative to the quadrant of any compact subset of $\{0\le r<\infty,\ \delta=0,\ 0\le H\le M\}$. There is also smooth continuation in $(a,f,H)$ to $a=0$ on compact $f$ intervals including zero. Both claims hold for $g=j/H^3$, interpreted at $H=0$ by continuation.

First construct the matching system near $\delta=0$. Set $X=(u,v,q)^T$ with $q=v'/t$. On the short branch, in coordinate $y=x/a$, write $X=(U,V_s,q)^T$. Then

$$
U_y=-HU-rq-aj,\qquad (V_s)_y=rq,\qquad q_y=r(V_s-U)/2.
\tag{1}
$$

This propagation and the integral in the mass condition are analytic in the parameters. On the long branch, $z=(x-a)/b$, the system is

$$
\delta X_z=A X-\delta b j e_1,\qquad
A=\begin{pmatrix}H\delta&0&-1\\0&0&1\\-1/2&1/2&0\end{pmatrix}.
$$

At $\delta=0$ its eigenvalues are $0,-1,1$, with eigenvectors $(1,1,0)^T,(-1,1,-1)^T,(-1,1,1)^T$. They continue analytically for small $\delta$, uniformly over the height interval, by simplicity. Write $\lambda_0,\lambda_-,\lambda_+$ for the eigenvalues. The left zero eigenvector at $\delta=0$ is $(1,1,0)/2$ in dual normalization, so $\lambda_0/\delta$ extends analytically with value $H/2$.

In this eigenbasis each coefficient $c(z)$ satisfies $c'=(\lambda/\delta)c-bj d$ with $d$ the component of $e_1$. Take data at $0$ for the slow and negative modes, at $1$ for the positive mode. For a fast mode the formula with endpoint $z_0$ is

$$
c(z)=e^{\lambda(z-z_0)/\delta}c(z_0)
 -bj d\,\frac{\delta}{\lambda}\big(e^{\lambda(z-z_0)/\delta}-1\big).
$$

Its two endpoint values and its integral extend smoothly through $\delta=0$, because the decaying exponential at the far end is flat there. The slow mode is regular directly by its differential equation. Thus the six matching equations (short and long values equal at both ends) and mass equation are a smooth linear system for three short initial data, three long modal data and $j$.

At $\delta=0$ the fast modes change neither the total trace $u+v$ nor the integrated mass. The slow density $W$ in either component solves

$$
W'=(HW-j)/2,\qquad \int_0^1 W\,dz=1.
\tag{2}
$$

Matching at the two ends is exactly

$$
q(0)=(V_s-U)(0)/2,\qquad q(1)=-(V_s-U)(1)/2,\qquad
(U+V_s)(0)=2W(1),\quad (U+V_s)(1)=2W(0).
\tag{3}
$$

Indeed at the long right endpoint the surviving fast eigenvector is $(-1,1,1)^T$, and at its left endpoint it is $(-1,1,-1)^T$. Their amplitudes are uniquely fixed by (3). We establish nonsingularity of this limit system next.


## 2. The short-branch problem and its strict rate dependence

Write $w=U+V_s$ and $m=(w(0)+w(1))/4$. For $\delta=0$, equation (1) gives $w'=-HU$. Extend $w$ constantly past each endpoint of the short branch. For $r>0$, (3) is exactly the condition that $V_s$ extend to the bounded solution on the line of
$(-\partial_y^2+r^2)V_s=r^2w/2$. Thus $V_s=G_r*w/2$ with $G_r(y)=r e^{-r|y|}/2$. Since $w(y)=2m-(H/2)\int_0^1\operatorname{sgn}(y-z)U(z)\,dz$, subtraction yields

$$
U=m F,\qquad F=(I+H K_r)^{-1}1,\qquad
K_r(y,z)=\tfrac14\operatorname{sgn}(y-z)(1+e^{-r|y-z|}).
\tag{4}
$$

Here the kernel acts on $[0,1]$. We used $G_r*\operatorname{sgn}(y)=\operatorname{sgn}(y)(1-e^{-r|y|})$. The operator $I+H K_r$ is invertible on real $L^2$ by skew-adjointness (both it and its adjoint are bounded below by one). This representation also reconstructs a solution of (1) and the two short boundary conditions in (3) for any $m$. At $r=0$, $V_s,q$ are constant and the boundary conditions give $V_s=m=(U(0)+U(1))/2$, recovering (4) with

$$
F(y)=\frac{2e^{-Hy}}{1+e^{-H}}.
$$

Let $Q=\int_0^1 F$ and $D=H Q/4$. For $H>0$ we now prove

$$
D_r>0\quad(0\le r<\infty),\qquad
D(0)=\tfrac12\tanh(H/2),\qquad D(\infty)=\tanh(H/4).
\tag{5}
$$

The last value follows by operator-norm convergence in (4) to the kernel $\operatorname{sgn}(y-z)/4$, which amounts to replacing $H$ by $H/2$ in the formula at zero. For the derivative, the reflection $y\mapsto 1-y$ reverses the sign of $K_r$ and therefore conjugates $I+HK_r$ to its adjoint. Differentiating (4),

$$
Q_r=\frac H4\iint_{[0,1]^2}
       (y-z)e^{-r|y-z|}F(1-y)F(z)\,dy\,dz .
\tag{6}
$$

Once $F$ is positive and strictly decreasing, pairing the regions $y>z$ and $y<z$ gives strict positivity. The assertion about $F$ holds at $r=0$.

To prove it for $r>0$, solve the constant-coefficient system (1) at $a=0$. The characteristic polynomial is
$$
(\lambda+H)(\lambda^2-r^2/2)-r^2\lambda/2 .
$$
Testing its signs at $-r,-r/\sqrt2,0,r/\sqrt2,r$ and at $-H$ shows that the three roots satisfy
$$
\lambda_1<-\max(r,H),\quad
\max(-r/\sqrt2,-H)<\lambda_2<0,\quad r/\sqrt2<\lambda_3<r.
$$

Write $U=\sum c_i e^{\lambda_i y}$, with corresponding coefficients $v_i c_i$ in $V_s$, where $v_i=r^2/(r^2-2\lambda_i^2)$ and $\lambda_i v_i=-(H+\lambda_i)$. The first two conditions of (3) say
$$
\sum A_i c_i=\sum t_i A_i c_i=0,\qquad
A_i=\lambda_i v_i(1-\lambda_i/r),\quad
t_i=e^{\lambda_i}\frac{r+\lambda_i}{r-\lambda_i}.
$$
Here $t_1<0<t_2<t_3$, and $A_i$ have signs $+,-,-$. The one-dimensional kernel therefore has a representative with coefficients of signs $+,+,-$, giving $U'<0$.

This representative also satisfies $U(1)>0$. Indeed write $B_i=\lambda_i v_i(1+\lambda_i/r)$, all negative. For $s=-\lambda_1/r>1$,
$|B_1|/r=s(s-1)/(2s^2-1)<1/2$, whereas for $s=\lambda_3/r\in(1/\sqrt2,1)$,
$|B_3|/r=s(1+s)/(2s^2-1)>2$. We also have $|B_2|<|B_3|$ by the formula $(H+\lambda_i)(1+\lambda_i/r)$ for those two magnitudes. Eliminating the last coefficient using the boundary at $1$ gives
$$
U(1)=\sum_{i=1,2} c_i e^{\lambda_i}(1-B_i/B_3)>0.
$$
Finally $\int U^2=m\int U$ by (4) and skew-adjointness, so $m>0$ and normalization to $m=1$ preserves the signs. This proves (5).

We have $w(0)=2m(1+D)$ and $w(1)=2m(1-D)$. Solving (2) gives
$$
m=\frac1{1-D(\coth(H/4)-4/H)},\qquad
j(r,0,H)=H-\frac4{D^{-1}-\coth(H/4)+4/H}.
\tag{7}
$$
For example $W(z)=j/H+2mDe^{Hz/2}/(e^{H/2}-1)$. The denominator for $m$ is positive by (5) and $0<\coth x-1/x<1$ for $x>0$. At $H=0$, $D=0$, $m=1$, $W=1$, $j=0$ directly. This proves nonsingularity, since with zero mass in (2) the same computation forces $m=j=0$ and annihilates every component. Equation (7) and (5) imply $j_r(r,0,H)<0$ for $H>0$.

## 3. Bounded frequencies and division by the cube of the height

For bounded $f$, propagate $(u,v,v')$ with initial data at the short-branch entrance, plus $j$. On the short branch use $y=x/a$, giving $u_y=-Hu-a(v'+j)$, $v_y=av'$, $(v')_y=af(v-u)$. The long branch also has regular coefficients in its unit coordinate. Impose periodicity of $u,v$ and both unit integrals. Periodicity of $v'$ follows by integration even at $f=0$.

At $a=0$ only the long interval of length one remains. Denote its values at the outgoing and incoming sides of the collapsed short branch by $0+$ and $1-$ respectively. The matching conditions are
$$
u(0+)=e^{-H}u(1-),\qquad v,\ v'\ \text{periodic}.
$$
Set $A_*=u(1-)-u(0+)$. Then $j=H-A_*$. On the circle $u'=Hu-v'-j-A_*\delta_0$ in distributions. For $k=2\pi n\ne0$,
$$
(ik R_k-H)\widehat u_k=-A_*,\qquad
R_k=\frac{k^2+2f}{k^2+f},\qquad
\widehat v_k=\frac{f}{k^2+f}\widehat u_k.
$$
The symmetric Fourier sum at the jump is the average trace $A_*\coth(H/2)/2$ for $H>0$. Pairing opposite modes gives
$$
A_*^{-1}=\tfrac12\coth(H/2)-S(f),\qquad
S(f)=\sum_{k\ne0}\frac{H}{H^2+k^2 R_k^2}.
\tag{8}
$$
The right hand side equals $1/H$ at zero by the Fourier sum for $u(x)=He^{Hx}/(e^H-1)$ and is strictly increasing with positive derivative, including at zero, since $R_k'>0$. Differentiation on bounded intervals is justified by a summable $O_M(k^{-4})$ bound. This also proves nonsingularity: for the homogeneous system, replace the constant Fourier mode $1$ of $u$ by zero, so $A_*$ times the positive right hand side is zero, forcing all modes and $j$ to vanish. If $H=0$, the jump is zero and the equations give the same uniqueness directly. Consequently the normalized current extends smoothly to $a=0$ on all bounded frequency intervals, and $j_f(0,f,H)=-A_*^2 S'(f)>0$ in $(a,f,H)$ coordinates for $H>0$.

To finish the regularity claim, reflection $x\mapsto a-x$ replaces $V$ by $H-V$ and reverses the velocity, so $j$ is odd in $H$. At zero height $u=v=1$, giving $\partial_H j|_{H=0}=0$ by $j=-\int V'u$. These identities pass to the limiting matching systems by smoothness. Taylor division therefore gives a smooth $g=j/H^3$ in both parameterizations. The strict signs persist at zero height for this quotient:

* In (8) $A_*/H\to1$ and $-S'(f)/H$ has a finite strictly positive limit by termwise convergence.
* In (6) write $F=1+H F_1+O(H^2)$ with $F_1=-K_r1$. Then $F_1'=-1/2-(e^{-ry}+e^{-r(1-y)})/4<0$. Pairing the two halves of the square in (6) shows $Q_r/H^2$ has a strictly positive limit, since the coefficient of $H$ in $F(1-y)F(z)-F(1-z)F(y)$ is strictly positive for $y>z$. In (7) $j_r=-4m^2D_r=-m^2H Q_r$, proving $g_r(r,0,0)<0$.

## 4. The corner that selects the optimal frequency

At $r=\delta=0$, formula (7) gives $j=H-4/\mu$. At $r=0$, (6) gives
$$
D_r(0)=D(0)^2 L,
$$
since the density proportional to $F(y)=2e^{-Hy}/(1+e^{-H})$ has mean $1/H-1/(e^H-1)$. Hence $j_r(0,0,H)=-4L/\mu^2$.

For the $\delta$ derivative set $r=0$, so $\delta=1/t$ and $f=t^2/2$. As $t\to\infty$, for fixed $H>0$,
$$
t\big(S(t^2/2)-S(\infty)\big)
 \ \longrightarrow\
 H\int_{\mathbb R}\frac{3x^2+2}{4(1+x^2)^2}\frac{dx}{2\pi}
 =\frac{5H}{16}.
$$
In fact the difference per mode is $H/t^2$ times
$$
\frac{3x^2+2}{4(1+x^2)^2}
 \frac{k^2R_k^2}{H^2+k^2R_k^2}
 \frac{4k^2}{H^2+4k^2},\qquad x=k/t .
$$
The last two factors are bounded by one and converge to one uniformly away from $x=0$. The omitted small interval and both tails have arbitrarily small Riemann-sum mass by the first factor. Since $A_*(\infty)=4/\mu$ by continuity from (7), (8) yields $j_\delta(0,0,H)=-5H/\mu^2$.

Define $A=4L/(H^3\mu^2)$ and $B=5/(H^2\mu^2)$. Both extend continuously and positively to the full height interval, with $A(0)=1/24$, $B(0)=5/16$. The regularity proved above gives
$$
g=g(0,0,H)-Ar-B\delta+O_M((r+\delta)^2).
\tag{9}
$$
The remainder has gradient $O_M(r+\delta)$ and bounded Hessian. At fixed $a$, let $E=t\partial_t=r\partial_r-\delta\partial_\delta$. Then
$$
Eg=-Ar+B\delta+O_M((r+\delta)^2),\qquad
E^2g=-Ar-B\delta+O_M((r+\delta)^2).
\tag{10}
$$
In a sufficiently small square $0<r,\delta\le\epsilon$ the second expression is strictly negative. The path $r\delta=a/b$ traverses it for sufficiently small $a$, entering at $\delta=\epsilon$ with positive first expression and leaving at $r=\epsilon$ with negative first expression. There is exactly one critical point in the square, with negative second derivative.

At that point $Ar=B\delta+O_M((r+\delta)^2)$ implies $r,\delta$ are comparable, by further shrinking $\epsilon$ using the positive minima of $A,B$. Therefore both are of order $\sqrt a$ and $r/\delta=B/A+O_M(\sqrt a)$. Since $r/\delta=2abf$, this proves the asserted frequency expansion. Also $Ar+B\delta=2\sqrt{ABa/b}+O_M(a)$ there, giving the stated current expansion from (9).

## 5. Frequencies beyond the short-branch scale

We need an estimate uniform as $a\to0$. We adapt the two-corner calculation of the [proposal](https://github.com/DelicateNorman/flashing-ratchet-resonance/blob/b745916a45cb8220228d1ee2c61c942a67aa082b/proof.md), retaining the powers of $a$. For $0<a\le1/3$ and large $r=at$,
$$
\frac{J}{H^3}=
\frac{1-a^2/b^2}{8 Z_+ Z_-\,r^2}+O_M(r^{-3}),\qquad
Z_\pm=\int_0^1 e^{\pm V/2}.
\tag{11}
$$
The error after $E$ differentiation is also $O_M(r^{-3})$. Hence the derivative is strictly negative for sufficiently large $r$, uniformly over the heights.

Here are details. Use the periodic convolution $G_t$ obtained by summing $t e^{-t|x|}/2$ over integer translates, and $B_t=I-G_t*$. We use $|\arg t|<\pi/6$, and $H$ real in $[0,M]$ or in a fixed small complex disk about zero. The factors $Z_\pm$ are independent of $a$ and bounded away from zero on this set. For $P=(u+v)/2$, $D_x=V'/2$, put $P_*=e^{-V/2}/Z_-$. Then $v=G_t*P$ and
$$
P'+D_xP=-J-D_x B_tP,\qquad
J=-Z_+^{-1}\int D_x e^{V/2} B_tP .
$$

The inverse taking $h$ to the mean-zero solution of $p'+D_xp=h-c$, where $c=Z_+^{-1}\int e^{V/2}h$, is bounded from the norm $\|h\|_1+a\|h\|_\infty$ to $\|p\|_\infty+a\|p'\|_\infty$, uniformly. Indeed integrating the equation with factor $e^{V/2}$ and fixing the constant by the mean bounds $\|p\|_\infty$ by $C_M\|h\|_1$, then the derivative bound follows since $a\|D_x\|_\infty\le M/2$ for real heights (with an enlarged constant in the disk). Also $\|D_x\|_1$ is bounded and $\|B_tP\|_\infty\le C\|P'\|_\infty/|t|$ by the first absolute moment of the kernel. Thus the fixed point for $P-P_*$ is a contraction for $|r|$ large, and
$$
\|P-P_*\|_\infty+a\|P'-P_*'\|_\infty=O_M(1/|r|).
$$
The convergent series is holomorphic in $t$ in the stated sector and in $H$ in the disk.

Set $F_x=D_x e^{V/2}$. Since $t^2 B_tP=-\partial_x(G_t*P')$ in distributions,
$$
t^2 J=- Z_+^{-1}\int (G_t*P')\,dF_x.
$$
The variation of $F_x$ is $O_M(1/a)$, so replacing $P'$ by $P_*'$ costs $O_M(1/(a^2|r|))$. On the open branches $dF_x=D_x^2e^{V/2}dx$, of density $O_M(1/a^2)$. The $L^1$ error of replacing $G_t*P_*'$ by $P_*'$ is $O_M(1/|r|)$ by the translation estimate for bounded variation and $\operatorname{Var}P_*'=O_M(1/a)$. At each corner the convolution equals the average of the two traces up to $O_M(1/(a|r|))$. Indeed the one-sided Lipschitz constants are $O_M(1/a^2)$ out to distance $a$, and the kernel mass in absolute value beyond $a$ is $O(e^{-c|r|})$. Its two half-line integrals equal $1/2$ each before periodization.

The two resulting jump terms in the integral cancel, since each equals $-(D_{\rm right}^2-D_{\rm left}^2)/(2Z_-)$ using the traces of $D_x$. The smooth pieces leave
$$
t^2 J=(Z_+ Z_-)^{-1}\int D_x^3\,dx+O_M(1/(a^2|r|))
=\frac{H^3(a^{-2}-b^{-2})}{8Z_+ Z_-}+O_M(1/(a^2|r|)).
$$
In the resulting expansion for $J$, the $O_M(|r|^{-3})$ remainder vanishes to order at least three in $H$ by the symmetry and first-variation identity of Section 3, extended to complex $t$ by analyticity. Dividing by $H^3$ in the small disk preserves the bound by the maximum principle, while outside a smaller disk the division is harmless. Cauchy's derivative estimate on circles of radius proportional to $t$ centered at positive real $t$ gives the differentiated estimate in (11).

## 6. Completing the proof

Fix the square in (10) and take $R>\epsilon$ sufficiently large for (11). When $\delta\ge\epsilon$, $f\le 1/(2b^2\epsilon^2)$ is bounded and the positive $g_f$ of Section 3 at $a=0$ persists uniformly by compactness. When $\epsilon\le r\le R$, $\delta=a/(br)\to0$ uniformly, so $Eg$ converges uniformly to $r g_r(r,0,H)$, strictly negative on that compact set by Sections 2 and 3. For $r\ge R$, (11) gives the same sign. These regions and the square cover every positive rate. This proves the theorem.
