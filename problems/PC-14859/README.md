# Two extensive rings at one global density after matching the light layer and dark exterior

The disk mean in [曹皓玮 (@gitchw), #14584](https://github.com/gitchw/physics-commons-contributions/blob/2080e8218fa2a5b694fa18e106c3fbf5c70794c6/pc14859/proof.md) selects the width of an extensive stationary ring. I show that the **global** mean can select two distinct disk means, even with a specified reversal field, a dark exterior and matching of both derivatives and values. The mechanism is that higher interfacial order changes the amount of mass outside. I use the continuum equations (2) of [Fava, Ginelli and Mahault](https://arxiv.org/abs/2604.24232v3) (FGM), with a circular outer domain and a narrow smooth reversal layer. The fold below pertains to the limiting stationary matching equations. I prove multiplicity for the finite smooth problem away from the fold.

## Setting and theorem

Use FGM's steady radial sector, zero particle current and tangential nematic order $S=-2Q_{rr}\ge0$. Radius $R$ is illuminated, the system radius is $TR$ with $T>1$, and $\gamma=T^{-2}$. Impose regularity at the origin, $S(TR)=0$ and no particle flux. Define as in #14584

$$
D=D_\rho+v_0\pi_0/\alpha,\quad a=v_0\pi_2/(2\alpha D),\quad
b=\pi_1D_\rho/v_0,\quad K=D_Q+ab,\quad
w^2=2\mu a^2/\xi,\quad \ell=\sqrt{K/(\mu w^2)}.
$$

Take positive physical coefficients. Put

$$
\tau=ab/K,\quad \zeta=\kappa v_0/(\alpha D),\quad
d_0=\frac{1-e^{-(1-\tau)\zeta}}{1-\tau},\quad
C=\rho_c/w^2,\quad B_M=-2/9,\quad M=C+B_M .
$$

Assume $0<\tau\le1/2$, $M>0$ and $\tau M<1-\gamma$. Take any smooth nonnegative unit-integral light profile supported strictly inside $0<t<1$, rescaled in physical radius to $R<r<R+\delta\ell$. This convention locates $R$ at the inner edge of the transition. Denote the normalized radial field by $g_R$. The mean over the entire system in units $w^2$ is $m$.

Define
$$
P(u)=\tau u+\tfrac94(1-2\tau)u^2+\tfrac92\tau u^3,\quad
K_1(u)=(M+u)P(u),\qquad
G(u)=K_1(u)-(1-\gamma)(M+u).
$$

For any fixed
$$
\min_{[0,2/3]}G<g_*<G(0)
$$
and sufficiently small fixed $d_0>0$, set $m=M+d_0g_*$. For all sufficiently small $\delta>0$ and sufficiently large $R/\ell$, there are at least two nonnegative stationary solutions with this **same** global mean. They have disjoint ranges of illuminated disk means and both have order occupying a positive area fraction as $R$ grows. In the joint limit $\delta\to0$, $R/\ell\to\infty$, their limiting relative widths are

$$
1-s_i=\tfrac34 d_0 K_1(u_i)+O(d_0^2),\qquad
G(u_i)=g_*,\quad 0<u_1<u_2<2/3.
$$

Here the expansion in $d_0$ is taken after the indicated geometric limits. Nothing requires a relation between the two geometric small parameters.

## Equations and light transition

Write $x=r/R,\ \epsilon=\ell/R,\ y=aS/w^2,\ h=\rho/w^2-C-y$. Use primes for $x$ derivatives. The radial reduction of #14584 §2 follows by substituting $p_r=D_\rho\partial_r\rho/v_0$ into FGM (2), with radial tensor divergence $-\partial_r S/2-S/r$. In the present variables it gives

$$
h'=2y/x+d,\quad
\epsilon^2\mathcal L y+f(y,h)=-\tau\epsilon^2(d'-d/x),\quad
d=-\zeta Rg_R(Rx)(C+h+y),
$$
$$
\mathcal L y=y''+y'/x-4y/x^2,\qquad
f(y,h)=y(h+y-y^2),\quad
F(y,h)=hy^2/2+y^3/3-y^4/4.
$$

In particular $[x^2(C+h)]'=2x\rho/w^2+x^2 d$. The disk mean is exactly $C+B$ for $B=h(1)$. Let $u=y(1)$, $v=\epsilon(y'+\tau d)$. Across $[1,A]$ with $A=1+\epsilon\delta$ integrate

$$
 y'=v/\epsilon-\tau d,\qquad
 v'=-v/x+4\epsilon y/x^2-f/\epsilon+2\tau\epsilon d/x .
$$

Uniformly for bounded incoming data as $\epsilon,\delta\to0$ the outgoing data are
$$
 h_A=B-\Delta+o(1),\qquad y_A=u+\tau\Delta+o(1),\qquad
 v_A=v(1)+o(1),\qquad \Delta=d_0(C+B+u).
$$
Indeed in the stretched variable $(x-1)/(\epsilon\delta)$ only the terms in $d$ in $h',y'$ survive. Thus $C+h+y$ is multiplied by $\exp[-(1-\tau)\zeta]$. The limiting ODE is linear with bounded solutions on the unit interval. Continuous dependence on the bounded data proves the uniform estimate by restricting first to a ball containing these limiting trajectories in its interior. The term in $d'$ in the original equation makes the order jump essential.

## Matching and the fold

Take $B>B_M$ close to $B_M$, $Y=(1+\sqrt{1+4B})/2$, $E(B)=F(Y,B)$. We use the extensive interior branch of #14584 and a disordered exterior with $B-\Delta<B_M$. For $0<u<2/3$ the limiting slope on the inside is $-\sqrt{2(E(B)-F(u,B))}$. Outside it is $-\sqrt{-2F(u+\tau\Delta,B-\Delta)}$. We justify these limits and their simultaneous realization below. Equality requires

$$
J(B,u)=E(B)-F(u,B)+F(u+\tau\Delta,B-\Delta)=0.
$$

The limiting global mean is $C+B-(1-\gamma)\Delta$ since the dark bulk has zero order and constant $h=B-\Delta$. At $d_0=0$, $J=E(B)$ and $E'(B_M)=2/9$. Uniformly in $u\in[0,2/3]$ a smooth root $B_*(u)$ exists near $B_M$ with

$$
 B_*(u)=B_M+d_0 K_1(u)+O(d_0^2),\qquad
 m_*(u)=C+B_*(u)-(1-\gamma)d_0(C+B_*(u)+u)
 =M+d_0 G(u)+O(d_0^2).
$$

These expansions hold in $C^2$ by smooth implicit differentiation. Indeed
$P(u)=\tfrac92[u^2/2-\tau f(u,B_M)]$.
The polynomial $P$ increases from zero to one, $G''>0$, $G'(0)<0$ and $G(2/3)>0>G(0)$. Thus the limiting mean has an interior nondegenerate minimum at small positive $d_0$. The two roots for the target mean are simple and approach $u_1,u_2$. On compact neighborhoods of both roots we have $B_*>B_M$ and $B_*-\Delta<B_M$ since $0<P<1$. The widths follow from #14584 §3,
$s=\sqrt{3Y/2}\exp(2/3-Y)$, with $1-s=\tfrac34(B-B_M)+O((B-B_M)^2)$. Hence they are separated. Only interior $u$ satisfying the strict inequalities are used for the physical branches.

For example take $M=1$, $\gamma=\tau=1/4$, $g_*=-0.78$. Then $G(1/8)<g_*<G(0)$. At $d_0=10^{-3}$, eliminating $B$ via the exact limiting global mean and bracketing $J$ gives $u$ near $0.08038$ and $0.18404$. The disk excesses $B-B_M$ are approximately $3.03\times10^{-5}$ and $1.08\times10^{-4}$. The accompanying script checks signs with rational bounds on $Y$. These values illustrate the limiting equations. The existence theorem below uses sufficiently small parameters without claiming a finite-radius error bound at these values.

## Constructing finite smooth solutions

Here are details ensuring the algebraic matches persist. Fix small $d_0$ first. Surround each simple root of $m_*(u)=m$ by a small closed interval $I\subset(0,2/3)$ on which $m_*'$ has constant nonzero sign $\sigma$. Use $B=B_*(u)+q$ with $|q|\le q_0$ sufficiently small. On each rectangle retain the strict inequalities above, $B<0$, $C+B-\Delta>0$, and $\partial_B J>0$. Choose rectangles so their ranges of $B$ are disjoint. At the endpoints of $I$, the signs of $C+B-(1-\gamma)\Delta-m$ persist for all these $q$. Constants below can depend on the rectangle.

### Interior

Use the clipped fixed point construction of #14584 §§5.1 and 5.3. We specify it to make clear how its boundary slope enters. For a continuous trial function on $[0,1]$ clip to $l\le t\le1$, set $p_t=B-2\int_x^1t(r)\,dr/r$ and solve the linear equation
$\mathcal L z=-\epsilon^{-2}f(t,p_t)$ with $z(0)=0,\ z(1)=u$. This is a continuous compact map into $C[0,1]$, also continuous for the derivative at 1. Indeed with right side $b_t$ the output is
$$
z(x)=ux^2-x^2\int_x^1 s^{-5}\int_0^s r^3 b_t(r)\,dr\,ds,
$$
where $|b_t|\le C_\epsilon(1+|\log x|)$.

Choose $B_M<p<\min B$ and $c<1$ close enough to 1 that $\min B+2\log c>p$. Take the even pulse $W''+f(W,p)=0$, $W(0)=2/3,\ W'(0)=0$, until its first zeros on either side. They occur in finite time since $F(2/3,p)>0$ strictly exceeds $F(t,p)$ for $0\le t<2/3$ and $f(2/3,p)>0$. Set $l=\sqrt{c/x}\, W((x-c)/\epsilon)$ on that support and zero elsewhere. With $k=\sqrt{c/x}$, the residual $(\epsilon^2\mathcal L l+f(l,p_t))/l$ inside is
$$
 p_t-p+(k-1)W-(k^2-1)W^2-15\epsilon^2/(4x^2)>0
$$
for small $\epsilon$, because $p_t\ge B+2\log x$. The upper constant 1 has negative residual. At a fixed point neither obstacle can be crossed by the scalar maximum principle applied to the difference (the lower corners are upward). Thus $h=p_y$, $y=z$ solve the equations. The integral formula then improves $y=O(x^2(1+|\log x|^2))$ to $O(x^2)$ and $y'=O(x)$ at zero.

For precision, uniformly over such fixed points, #14584 §§3, 5.3 and 5.5 imply $h(0)\to B_M$, the stated extensive profile with disk parameter $B$, and
$\epsilon^2 y'(1)^2/2+F(u,B)=E(B)+o(1)$.
The cited results apply along any convergent subsequence of boundary parameters. Indeed $h$ is bounded below by the estimate $xy'\ge(\sqrt3-1)y$ where $h\le B_M$ starting at zero (#14584 Eq. 11), integrated against $h'=2y/x$. A zero-order bulk limit is excluded by $y(c)\ge2/3$, $h(c)>p$ and the positive energy at a crossing of $2/3$ on the way from the putative disordered core to $c$. The energy compactness extends to the endpoint by rescaling on left intervals of length $\epsilon$ (bounded $y$ gives one bounded scaled slope and the ODE propagates it). This uses the classification before the density sign check as in #14584 §5.1. Since $C+B_M>0$, density is positive eventually.

The endpoint slope must have the **negative** sign. Otherwise rescaling in $(x-1)/\epsilon$ gives a nonnegative solution on the whole left half-line at energy $E(B)>0$ with positive final slope. Backwards it reaches zero with nonzero speed in finite time since $F(t,B)<E(B)$ throughout $[0,u]$, impossible. In particular the incoming slope is uniformly bounded.

### Exterior

Take a bounded scalar trial slope $v_0^{\rm in}\in[-N,N]$ with $N$ strictly larger than the limiting interior slope magnitudes plus one. Use it in the layer integration above together with $u,B$. For small $\epsilon,\delta$ the layer has positive density and positive order throughout by its limiting solution. Choose a constant $p_e$ strictly between all outgoing $h_A$ and $B_M$. Let $U(x)=W_e((x-A)/\epsilon)$, where
$$
 W_e'=-\sqrt{-2F(W_e,p_e)},\quad W_e(0)=y_A .
$$
This solution decays exponentially, uniformly because $F(t,p_e)/t^2\le (p_e-B_M)/2<0$. Clip a continuous exterior trial on $[A,T]$ to $0\le t\le U$, form $p_t=h_A+2\int_A^x t(r)\,dr/r$ and solve $\mathcal L z=-\epsilon^{-2} f(t,p_t)$ with data $z(A)=y_A,\ z(T)=0$. This compact continuous map uses a regular linear Dirichlet problem. Since $p_t\le h_A+O(\epsilon)<p_e$, the upper residual
$$
 U(p_t-p_e)+\epsilon W_e'/x-4\epsilon^2 U/x^2
$$
is negative. Thus at fixed points $0\le y\le U$ and $h=B-\Delta+o(1)$ uniformly. Rescaling from $A$ gives a nonnegative limiting half-line orbit bounded above by an exponentially decaying function. Its energy is zero by convergence to zero with bounded second derivative. This yields the negative outgoing slope specified above, uniformly by subsequences. The dark region has positive density and only $O(\epsilon)$ integrated order. The total mass therefore obeys the claimed limiting formula uniformly.

### Simultaneous matching by fixed point

Take the product of the two function maps and three scalar coordinates $v_0^{\rm in},q,u$. For the scalar outputs use projections onto their respective closed intervals of
$$
 \epsilon z_{\rm in}'(1),\qquad
 q-[\epsilon z_{\rm out}'(A)-v_A],\qquad
 u-\sigma(m_{\rm calc}-m).
$$
Here $z$ denotes the two linear outputs. Compute $m_{\rm calc}$ as $\gamma(C+B)$ plus the integral of $2\gamma x(C+h+y)$ in the layer and exterior, using the layer solution and the exterior clipped trial with its $p_t$. This is continuous. The maps are compact and continuous on a product of closed balls and intervals mapped into itself since clipping bounds the function outputs for fixed $\epsilon,\delta$. Schauder gives a fixed point.

At any such point the interior estimates ensure the slope projection is inactive. The slope mismatch then tends uniformly to
$$
 \sqrt{2(E(B)-F(u,B))}-\sqrt{-2F(u+\tau\Delta,B-\Delta)},
$$
whose sign at $q=\pm q_0$ is that of $q$ by $J$. Consequently the second projection cannot fix either endpoint. The same holds for the last projection by the strict mass signs on the endpoints of $I$. All three matching equations thus hold exactly. Values and derivatives join smoothly as the field vanishes near the layer endpoints. There is one solution in each rectangle. As $\epsilon,\delta\to0$ the two parameter pairs converge to the respective unique limiting matches, proving the assertion.

## Interpretation and limits

These are solutions of the reduced continuum PDE. The thin transition can generate large polar gradients, and no microscopic moment-realizability or stability claim is made. The circular exterior and the imposed outer tensor condition matter. The fold supplies a stationary mechanism for multiple widths at one density. Identifying the selected branch, a microscopic map from repelling torque to the coefficients, or a sharp transition versus crossover for the stochastic rods remains open.

## Research record

[PC-14859](https://openrsi.foundation/openrsi-physics/commons/p/PC-014859/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational interval signs bracket two solutions of the limiting slope and mass conditions at each of three small trapping strengths. The finite smooth existence result uses the fixed point proof, with no numerical continuation assumed.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
