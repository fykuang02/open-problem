# Finite-ring energy with a vanishing absolute error

This appendix estimates the energy attached to real roots of [(F1)](finite.md). The estimates are independent of the identification of their eigenstate. The hypotheses below do not assert existence for a particular boundary condition.

## Statement

Fix $U>0$, put $u=U/4$, and take $N\le L$, $N/L\to1$, with $N=2M+d$ and $d\in\{0,1\}$. Assume strictly increasing real lists $k_j,\Lambda_a$ symmetric under reflection and reversal. Use spin variables $\Lambda_a=u x_a$ in the notation of (F1). Set
$$
 \rho_L=L^{-1}\sum_j\delta_{k_j},\qquad
 \sigma_L=L^{-1}\sum_a\delta_{\Lambda_a},\qquad p_L=\sin_*\rho_L .
$$
With $\theta_v(y)=2\arctan(y/v)$ and $K_v(y)=\theta'_v(y)/(2\pi)$, write
$$
 \begin{aligned}
 Z_L(k)&=\frac{k+\int\theta_u(\sin k-y)\,d\sigma_L(y)}{2\pi},\\
 W_L(x)&=\frac{\int\theta_u(x-y)\,dp_L(y)-\int\theta_{2u}(x-y)\,d\sigma_L(y)}{2\pi}.
 \end{aligned}
$$
We assume precisely the centered equations
$$
 Z_L(k_j)=\frac{j-(N+1)/2}{L},\qquad
 W_L(\Lambda_a)=\frac{a-(M+1)/2}{L}.
$$
Then, for the thermodynamic energy $e$ in [the main proof](README.md),
$$
 \boxed{\displaystyle -2\sum_{j=1}^N\cos k_j=L e(N/L)+o(1).} \tag{Q1}
$$
All constants may depend on the fixed coupling. This covers $N=L$ and $N=L-1$ and requires no rate for $N/L\to1$. The odd-particle offset in the spin counting function is visible at infinity but contributes no order-one term to this total energy.

## 1. The exact cumulative identity and its boundary values

For a finite measure $\nu$ on $\mathbb R$ let $F_\nu(x)=\nu((-\infty,x])-\nu(\mathbb R)/2$. Define
$$
 s(x)=\frac{1}{4u}\operatorname{sech}\frac{\pi x}{2u},\qquad
 b=K_u*s,\qquad Bf=b*f.
$$
Both $s,b$ are strictly positive, smooth, of mass $1/2$, with bounded integrable derivatives of every positive order. With transform $\int e^{-itx}f(x)\,dx$, the multipliers of $K_v,s,b$ are $e^{-v|t|}$, $(2\cosh ut)^{-1}$, $(1+e^{2u|t|})^{-1}$. In particular $(I+K_{2u}*)^{-1}=I-B$ and $(I-B)K_u=s$. These are identities of convolution kernels including the identity atom, so they apply also to bounded functions.

Put $S_L=F_{\sigma_L}$ and $h=W_L-S_L$. Since $K_v*F_\nu=F_{K_v*\nu}$ by Fubini, we have
$$
 W_L=K_u*F_{p_L}-K_{2u}*S_L
     = F_{s*p_L}+Bh . \tag{Q2}
$$
For the last equality substitute $S_L=W_L-h$ and apply $I-B$. In particular
$$
 W'_L=s*p_L+b'*h,\qquad K_u*\sigma_L=Bp_L-s'*h . \tag{Q3}
$$
Indeed $S_L=F_{s*p_L}-(I-B)h$ and we may convolve with $K_u$ before differentiating. The centering in (Q2) fixes all constants, including for unequal list lengths.

Let $\delta=1/(2L)$. The spin root equations give
$$
 h(\Lambda_a-)=\delta,\qquad h(\Lambda_a+)=-\delta,\qquad h(\pm\infty)=\pm d\delta .
$$
In fact $W_L(\pm\infty)=\pm(N-M)/(2L)$, while $S_L(\pm\infty)=\pm M/(2L)$. Thus the distance in counting values from the last root to the right endpoint is $(1+d)/(2L)$, and likewise on the left. It is a full step for odd $N$ and a half step for even $N$.

## 2. Controlling all spin gaps, then averaging the oscillations

We first prove $\|h\|_\infty\le C\delta$ on the whole line. Write $H=\|h\|_\infty$. If $H>\delta$, a maximum of the absolute value occurs strictly inside one of the root-free intervals by the boundary values and piecewise continuity. Reflection makes $h$ odd away from its jumps, so choose $x$ with $h(x)=H$. Let $r$ be the next root on the right, or $+\infty$ in the last gap.

For finite $r$, the constancy of $S_L$ between roots and monotonicity of $F_{s*p_L}$ give
$$
 H\le\delta+Bh(x)-Bh(r).
$$
The same bound holds at $r=+\infty$ with the limiting convolution, which exists by dominated convergence. Choose $\eta>0$ such that $\sup_{|z|\le\eta}\|b(\cdot+z)-b\|_1\le1/2$. If $r-x\le\eta$ then $H\le\delta+H/2$. For $r-x>\eta$, every $x<y<r$ satisfies
$$
 h(y)\ge H-Bh(x)+Bh(y)\ge0
$$
since $\|Bh\|_\infty\le H/2$. Put $c_\eta=\int_0^\eta b(y)\,dy>0$. For finite $r$ the interval $(r-\eta,r)$ therefore yields $Bh(r)\ge-(1/2-c_\eta)H$. For $r=+\infty$ this follows as well from $Bh(+\infty)=d\delta/2$. Thus $H\le\delta+(1-c_\eta)H$, proving the uniform bound. No monotonicity of $W_L$ in the spin tails has been assumed.

We next show $Lh\rightharpoonup^*0$ in $L^\infty(\mathbb R)$ against all $L^1$ tests. On a fixed compact interval $D$, $s*p_L$ is bounded below by
$$
 (N/L)\min_{x\in D,\ |y|\le1}s(x-y)>0
$$
uniformly for large $L$. By (Q3), $W_L'$ thus has a strictly positive lower bound on $D$, and $W_L',W_L''$ are uniformly bounded by the original formulas. On a complete inter-root interval in $D$, changing variables to $w=W_L(x)$ makes $h$ exactly $w$ minus the midpoint of a $w$-interval of length $1/L$. For a smooth test $\varphi$ supported in $D$, its transformed weight $\varphi(x)/W_L'(x)$ has a bounded derivative in $w$, uniformly there. Subtract the value at the midpoint. The integral of $Lh\varphi$ on this interval is then $O_D(L^{-2})$ for that test. There are at most $M$ complete intervals. The at most two partial boundary intervals have length $O_D(1/L)$ each, since $h$ stays bounded by $C\delta$ while its derivative between jumps is bounded below on $D$. Their contribution vanishes as well. Density of compactly supported smooth tests and the global $L^\infty$ bound prove the asserted weak convergence.

The translates $s'(x-\cdot)$ for $|x|\le1$ form a compact family in $L^1$, so convergence is uniform against this family by a finite net. Consequently
$$
 \sup_{|x|\le1}|(K_u*\sigma_L)(x)-(Bp_L)(x)|=o(L^{-1}). \tag{Q4}
$$
This is where cancellation improves the error beyond the elementary bound on the cumulative discrepancy.

## 3. A positive lower bound for the charge derivative

Write $a(x)={\bf1}_{|x|<1}/(2\pi\sqrt{1-x^2})$. We use the full-band inequality from [§3 of the main proof](README.md),
$$
 a(x)>2Ba(x)\quad (|x|<1).
$$
For completeness, it follows by applying $I-2B$ to $w_R(x)=\sqrt{(R^2-x^2)_+}$. The multiplier $\tanh(u|t|)$ factors as $|t|$ times $(2/u)\sum_{j\ge0}(t^2+\nu_j^2)^{-1}$, $\nu_j=(j+1/2)\pi/u$, by the product for $\cosh$. The first factor sends $w_R$ to $1-{\bf1}_{|x|>R}|x|/\sqrt{x^2-R^2}$ by differentiating the real boundary value of its Cauchy transform $z-\sqrt{z^2-R^2}$ normalized by $1/\pi$. Convolving with $\sum_j e^{-\nu_j|x|}/(u\nu_j)$ and integrating by parts on the exterior rays gives, for $|x|<R$,
$$
 (I-2B)w_R(x)=u-\frac2u\sum_{j\ge0}\cosh(\nu_j x)
          \int_R^\infty e^{-\nu_j y}\sqrt{y^2-R^2}\,dy .
$$
The derivative in $R$ is positive there, by local uniform convergence away from the endpoints and the strictly negative derivative of each integral. At $R=1$ divide it by $2\pi$ to obtain the inequality. In particular
$$
 c_0=\min_{|k|\le\pi}\left[\frac1{2\pi}
             +\cos k\,(2Ba)(\sin k)\right]>0 \tag{Q5}
$$
by continuity, including at the turning points.

We claim $Z_L'(k)\ge c_0/2$ for all real $k$ and large $L$. Here is a compactness argument that also allows real roots initially outside the principal period. The equations give $|k_j|\le\pi(N+M)/L\le3\pi/2$. Extract a subsequence with $\rho_L\to\rho$ weakly and hence $p_L\to p=\sin_*\rho$. The functions $Z_L$ are uniformly Lipschitz. Counting the first and last roots in an interval bounds its empirical mass by a constant times its length plus $1/L$. Thus $\rho$ has a bounded density. By (Q4), symmetry and $Z_L(0)=0$, the counting functions converge locally in $C^1$ to $Z$ with
$$
 Z'(k)=1/(2\pi)+\cos k\,(Bp)(\sin k).
$$
Here $Bp_L\to Bp$ uniformly on $[-1,1]$ by weak convergence and equicontinuity. On $A=\operatorname{supp}\rho$ we have $Z=F_\rho$, since every point there is approached by roots and the cumulative functions converge uniformly to their continuous limit. Differentiating on the equality set gives $\rho={\bf1}_A Z'$ almost everywhere, using that an absolutely continuous function has derivative zero almost everywhere on its zero set.

Since $Z(k+2\pi)-Z(k)=1$ and $\rho$ has total mass one, any pair $k,k+2\pi$ both in $A$ must consist of the two extreme support points. Hence almost every $x\in(-1,1)$ has at most one occupied inverse sine image of each cosine sign. Folding the preceding density gives contributions $a(x)+Bp(x)$ and $a(x)-Bp(x)$ for the two signs when present, each with the Jacobian already included. The folded measure has a density since the turning points carry no atoms. Thus $p\le\max(2a,a+Bp)$ there. For $D=(p-2a)_+$, extended by zero off $(-1,1)$, the full-band inequality gives
$$
 D\le{\bf1}_{(-1,1)}(Bp-a)_+\le BD .
$$
Integration forces $D=0$ since $b$ has mass $1/2$. Therefore $Z'\ge c_0$ on negative-cosine branches by (Q5) and $Z'\ge1/(2\pi)\ge c_0$ elsewhere. This works on every convergent subsequence, and the derivatives are periodic. It proves the claimed uniform finite-size lower bound.

## 4. Charge midpoint rule and the smoothed fixed point

Set $n_L=N/L$. Symmetry gives $Z_L(\pm\pi)=\pm1/2$, so there is a unique $Q_L\in(0,\pi]$ with $Z_L(Q_L)=n_L/2$, including $Q_L=\pi$ at half filling. All roots lie strictly inside $[-Q_L,Q_L]$. Their counting values are precisely the midpoints of the $N$ cells of length $1/L$ in $[-n_L/2,n_L/2]$, for either parity. Since $Z_L''$ is uniformly bounded and $Z_L'$ is bounded below, the inverse has bounded first and second derivatives there. For any $C^2$ test on $[-\pi,\pi]$, the composite midpoint rule therefore gives
$$
 \int f\,d\rho_L
 =\int_{-Q_L}^{Q_L} f(k)Z_L'(k)\,dk+O(L^{-2}\|f\|_{C^2}). \tag{Q6}
$$
Indeed the second derivative of $f\circ Z_L^{-1}$ is bounded by $C\|f\|_{C^2}$, and each midpoint cell has error at most that bound times $1/(24L^3)$.

For $0\le Q\le\pi$ define the map on $C[-1,1]$
$$
 \mathcal T_Q g(x)=\int_{-Q}^Q b(x-\sin k)
            \left[\frac1{2\pi}+\cos k\,g(\sin k)\right]dk .
$$
Its linear part is exactly
$$
 \mathcal C_Q g(x)=\int_{-\sin Q}^{\sin Q} b(x-y)g(y)\,dy ,
$$
by using a primitive in $\sin k$, also for $Q>\pi/2$. This is a positive operator of norm at most $1/2$, vanishing at $Q=\pi$. Let $g_Q$ denote the unique fixed point of $\mathcal T_Q$. Use $g^{(L)}=Bp_L$ on $[-1,1]$. The tests $f_x(k)=b(x-\sin k)$ have uniformly bounded $C^2$ norms. Applying (Q6) and (Q4) gives
$$
 \|g^{(L)}-\mathcal T_{Q_L}g^{(L)}\|_\infty=o(L^{-1}),
 \qquad \|g^{(L)}-g_{Q_L}\|_\infty=o(L^{-1})
$$
by contraction. Only smooth tests of the empirical measure have been used.

Define on the full period $D_Q(k)=1/(2\pi)+\cos k\,g_Q(\sin k)$ and set
$$
 m(Q)=\int_{-Q}^Q D_Q(k)\,dk,\qquad
 E(Q)=-2\int_{-Q}^Q\cos k\, D_Q(k)\,dk .
$$
The fixed point is precisely $B$ applied to the sine pushforward of the charge law $\mathbf1_{[-Q,Q]}D_Q(k)\,dk$, as in the balanced thermodynamic equations. Taking $f=1$ and $f=-2\cos k$ in (Q6), respectively, gives
$$
 n_L=m(Q_L)+o(L^{-1}),\qquad
 -\frac2L\sum_j\cos k_j=E(Q_L)+o(L^{-1}). \tag{Q7}
$$

## 5. Uniform mass inversion through the endpoint

The full-band fixed point is $g_\pi=2Ba$, since $\mathcal C_\pi=0$. Moreover $0\le g_Q\le g_\pi$. The lower bound follows from the positive Neumann series, and for the upper bound use
$$
 g_\pi-g_Q=(I-\mathcal C_Q)^{-1}
    \int_{[-\pi,\pi]\setminus[-Q,Q]} b(\cdot-\sin k)D_\pi(k)\,dk\ge0
$$
by (Q5). Thus $c_0\le D_Q(k)\le C$ uniformly, on the entire period. If $Q_1<Q_2$ and $J=[-Q_2,Q_2]\setminus[-Q_1,Q_1]$, subtracting the fixed point equations yields
$$
 g_{Q_2}-g_{Q_1}=(I-\mathcal C_{Q_2})^{-1}
      \int_J b(\cdot-\sin k)D_{Q_1}(k)\,dk .
$$
The difference is nonnegative with norm at most $C'(Q_2-Q_1)$. Therefore
$$
 \begin{aligned}
 m(Q_2)-m(Q_1)&=\int_J D_{Q_1}(k)\,dk+
 \int_{-\sin Q_2}^{\sin Q_2}(g_{Q_2}-g_{Q_1})(y)\,dy,\\
 2c_0(Q_2-Q_1)&\le m(Q_2)-m(Q_1)\le C''(Q_2-Q_1).
 \end{aligned}
$$
The energy $E(Q)$ is Lipschitz by the same supremum bound. Since $m(0)=0$ and $m(\pi)=1$, let $Q(n)$ be the inverse on $[0,1]$. Equation (Q7) now gives $|Q_L-Q(n_L)|=o(L^{-1})$. Substituting $E(Q(n_L))=e(n_L)$ from the thermodynamic equations into (Q7) and multiplying by $L$ proves (Q1). The argument uses no differentiability of the inverse at $n=1$ and no estimate uniform in $U\downarrow0$.
