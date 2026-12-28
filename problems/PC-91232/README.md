# A larger lower bound on the twist threshold of the radial hedgehog

**Partial result for [Physics Commons PC-91232](https://github.com/OpenRSI-Foundation/physics-commons/issues/10828).** With splay normalized to one, the unrestricted threshold satisfies
$$
 \boxed{\displaystyle \liminf_{K\to\infty} K^5(\log K)^2\kappa(K)>0.}
$$
This improves the proposers' $2^{-30}K^{-6}$ asymptotic lower bound by a factor growing as $K/(\log K)^2$ up to constants. No matching upper bound or optimality of the logarithms is claimed.

The construction uses the equatorial layer of [Rubtsov, §3](https://doi.org/10.5281/zenodo.25564308) and the exact core arc and variable recovery width of [Zhang and Cui, §§6–10](https://github.com/DelicateNorman/hedgehog-twist-threshold/blob/70774755135a4982bf88b2db0134c1e0f4219fcd/proof.md). The change is in how the angle falls to zero across the layer. Each meridional trajectory starts at its own radius with **purely azimuthal director**. It then follows a shifted copy of the arc. This cancels the principal bend term throughout the main part of the transition. It also allows trajectories to start with a different meridional slope from the core, since at departure this slope does not enter the director. The transition can then be much wider at radii of order one.

## 1. Energy and coordinates

Let $e=x/|x|$ and work first on all of space with a unit field $u\in H^1_{\rm loc}$ equal to $e$ outside a bounded set. Put $\sigma=\operatorname{div}u$, $\tau=u\cdot\operatorname{curl}u$, $b=(u\cdot\nabla)u$. The excess of the energy with integrand $\sigma^2+\lambda\tau^2+K|b|^2$ over the radial energy on a sufficiently large ball is
$$
 X=\int\left[(\sigma-2/|x|)^2+K|b|^2+\lambda\tau^2
                 -2|u-e|^2/|x|^2\right]dx .
$$
Indeed the first and last terms sum to $\sigma^2-4\operatorname{div}(u/|x|)$, with outer flux $4\pi R$ for $u/|x|$ and vanishing inner flux. The field $u(R\,\cdot)$ on the unit ball has trace $x$, and its energy is $16\pi+X/R$. Thus $X<0$ proves a lower bound on $\kappa(K)$ by monotonicity in $\lambda$.

Use cylindrical coordinates $(\rho,\phi,z)$, $t=\log\rho$, $Z=z/\rho$, $f=(1+S^2)^{-1/2}$, $f_0=(1+Z^2)^{-1/2}$. Set
$$
 u=f\cos P(e_\rho+S e_z)+\sin P\,e_\phi,\qquad
 \mathcal L=\partial_t+(S-Z)\partial_Z.
$$
Extend $S$ oddly and $P$ evenly from $Z\ge0$. With $a=\cos P$, $d=\sin P$, the scaled splay, two tangent components of bend, and twist are
$$
\begin{aligned}
 A&=f[(1+S_Z)a-d\mathcal LP]-Sf^3a\mathcal LS,\\
 B_1&=f(a\mathcal LP+d),\\
 B_2&=f^3a^2\mathcal LS+Sf d^2,\\
 C&=-f^{-1}P_Z+f S\mathcal LP+ad(Sf-f^3\mathcal LS).
\end{aligned} \tag{1}
$$
These are the identities of Zhang and Cui, §5. For verification, writing $U=(fa,d,Sfa)$, the columns of $\rho\nabla u$ in the moving basis are $(\partial_t-Z\partial_Z)U$, $(-d,fa,0)$ and $U_Z$. Take the trace, project the product with $U$ onto $(-df,a,-dfS)$ and $(-fS,0,f)$, and contract the curl with $U$. This gives (1), including the derivative of the cylindrical frame. For a scale $w>0$, the normalized excess is the integral on $Z\ge0$ of
$$
 (A-2f_0)^2+K(B_1^2+B_2^2)+\lambda C^2-2f_0^2|u-e|^2
 \quad\text{against}\quad \rho\,dt\,dZ/w . \tag{2}
$$
The normalization is $X/(4\pi w)$, since the volume element is $\rho^3\,dt\,dZ\,d\phi$ and the two halves contribute equally.

## 2. Parameters and the common angle profile

Let $c\downarrow0$, $m=\log(1/c)$ and choose fixed $0<\gamma,\beta\le1$ later. Use
$$
 k=1/1024,\quad K=k/c^2,\quad w=\gamma c^5,\quad
 \eta=\beta/m,\quad v=\eta w,\quad \lambda=w^2\eta^2 .
$$
All implicit constants below can be taken independent of $\beta,\gamma$ in this range, for sufficiently small $c$. Define
$$
 \delta=\tfrac12\log(1+c^2),\quad Y=c^{-3},\quad
 T=\tfrac12\log(1+Y^2),\quad R_*=T+2 .
$$
Use one continuous angle on the real line:
$$
 \psi(s)=
 \begin{cases}
 \pi/2 &s\le0,\\
 \pi/2-(\arctan c)s/\delta &0\le s\le\delta,\\
 \arcsin(e^{-s}) &\delta\le s\le T,\\
 (T+1-s)\arcsin(e^{-s}) &T\le s\le T+1,\\
 0&s\ge T+1 .
 \end{cases} \tag{3}
$$
On the long arc $\psi'\cos\psi+\sin\psi=0$. The short linear part at entry regularizes the singular derivative of the exact arc at zero.

Let $H$ be the physical core half-thickness divided by $w$. Use the following profiles:
* For $t\le0$, $x=t/c^2$, set $H=(1-(1+\eta c^2)x)e^x$.
* For $0\le t\le\delta$ set $H=1$.
* For $\delta\le t\le T$ set $y=(e^{2t}-1)^{1/2}$ and $H=(y+c)^2/(4cy)$.
* For $T\le t\le T+1$, with $s=t-T$ and $u_1=H'(T-)/H(T)-1$, set $H=H(T)\exp(s+u_1(s-s^2/2))$. For later times continue with $H/e^t$ constant.

The values match at every junction. The derivatives match except at $0$, where $H'(0-)=-\eta$ and $H'(0+)=0$. Set $D=wH/\rho$. The choice of derivative jump is essential below.

## 3. Transition and return to the radial field

Use a density $j$ on $[0,R_*]$,
$$
 j(s)=e^{-s}\theta(s),\qquad
 \theta(s)=
 \begin{cases}
 1 & s\le T+1,\\
 (1-(s-T-1)^2)^2 &T+1\le s\le R_* .
 \end{cases}
$$
Thus $j(0)=1$, $j(R_*)=j'(R_*)=0$. For $t<R_*$ write $l=\max(t,0)$ and define
$$
 W(t)=D(t)+v\int_l^{R_*}j(s)\,ds,\qquad
 g(t)=(c^2+\min(|t|,1))^{1/2},\qquad \ell(t)=cg(t)^2 .
$$
For $t\ge R_*$ put $W=D$. The relation $D'(0+)-D'(0-)=v$ makes $W$ continuously differentiable. A prime on a one-variable function denotes its ordinary derivative, taken piecewise where needed.

On $Z\ge0$ use the following three regions for $t<R_*$, and $S=Z$, $P=0$ beyond them.

1. In the core $Z=qD$, $0\le q\le1$, take $S=Z+qD'$, $P=\psi(t)$.
2. In the transition parameterize $D\le Z\le W$ by $l\le s\le R_*$:
$$
 Z=W(t)-v\int_s^{R_*}j(r)\,dr,\qquad
 S=Z+W'(t)+v j(s),\qquad P=\psi(s). \tag{4}
$$
3. In the recovery interval $Z=W+q\ell$, $0\le q\le1$, take $S=Z+(1-q)W'$, $P=0$.

For $t\ge R_*$ set $u=e$. In (4), $s$ increases at unit speed under $\mathcal L$ since $Z_s=vj$ and $Z_t|_s=W'$. Hence
$$
 \mathcal L P=\psi'(s),\quad P_Z=\psi'(s)/(v j(s)),\quad
 S_Z=1+j'(s)/j(s),\qquad
 \mathcal L S=W'+W''+v(j+j'). \tag{5}
$$
The trajectories have fixed $t-s\le0$. At the inner edge for $t>0$, $s=t$ and $W'+vj(t)=D'$, giving exact matching. For $t<0$, $s=0$ and the slope mismatch is $v$. Both directors there are exactly $e_\phi$. The jump of $D'$ at $t=0$ inside the core is likewise invisible. The outer edge has $S=Z+W'$ and $P=0$, as required for recovery. At $R_*$ both $W'$ and $D'$ vanish.

**Admissibility.** For fixed $c$, the support of the change has bounded $\rho$ and bounded $|Z|$. In the negative-time core $u=e_\phi$, even though $D\to0$ as $t\to-\infty$. In the transition the only issue at fixed $c$ is $s\uparrow R_*$. There $\psi=0$ and $\int j'^2/j\,ds<\infty$ due to the quadratic zero. Formula (5) and $\partial_t=\mathcal L-(S-Z)\partial_Z$ give square integrability in $Z$ of the scaled derivatives uniformly in $t$, using $dZ=vj\,ds$. All other pieces have bounded scaled derivatives for fixed $c$ since $\ell\ge c^3$, and $D$ is bounded below for $0\le t\le R_*$. The matching traces justify gluing across the graphs. Equivalently one can integrate by parts first up to $s=R_*-\epsilon$ and pass to the matching continuous trace. The transition shrinks to zero at $t=R_*$ and the field is continuous there. The weight for the scaled squared gradient is $\rho\,dt\,dZ$, integrable at $t=-\infty$ on bounded $Z$. The unchanged radial part is locally $H^1$, nonzero points on the axis have radial neighborhoods, and removing a ball about the origin in the weak derivative formula leaves a boundary term tending to zero by boundedness. This proves the required $H^1_{\rm loc}$ property.

## 4. Profile bounds used in the estimates

Put $E(t)=e^{-\max(t,0)}$, $F=H/\rho$, $h=H'/H$. Then
$$
\begin{aligned}
 F&\lesssim c^{-1},\quad |h|\lesssim c^{-2},\quad
 |\psi(t)|\lesssim E(t),\quad |\psi'(t)|\lesssim E(t)/g(t),\\
 |D'|+|W'|&\lesssim\gamma c^4 E/g,\qquad
 |D''|+|W''|\lesssim\gamma c^4 E/g^3 .
\end{aligned} \tag{6}
$$
The second derivative bounds are piecewise. To check the negative range, put $z=-t/c^2$. Derivatives of order $i=1,2$ of $F$ are at most $C c^{-2i}(1+z)e^{-z/2}$, and $g\le c\sqrt{1+z}$. On $[0,\delta]$, $F=e^{-t}$. On $[\delta,1]$, $y\asymp g$, $y'=O(1/y)$, $y''=O(1/y^3)$, and $4cH=y+2c+c^2/y$. On $[1,T]$ differentiate $y/e^t=\sqrt{1-e^{-2t}}$ in $F$, and use $\psi'=-1/y$. At exit $u_1=O(c/Y+Y^{-2})=O(c^4)$, giving the stated bounds there as well. For $W$ use $|j|+|j'|\lesssim e^{-t}$ at positive times. Also
$$
 \int_{\mathbb R}\rho E^2 g^{-p}dt\lesssim_p c^{2-p}\quad (p>2)
 \tag{7}
$$
by integration over $|t|\le1$ and exponential decay outside.

## 5. The core yields a strictly negative margin

For the idealized core put
$$
 A_0=(1+h)\cos\psi-\psi'\sin\psi,\qquad
 B_0=\psi'\cos\psi+\sin\psi .
$$
Its normalized contribution $J$ is the integral of
$H[(A_0-2)^2+KB_0^2-4(1-\cos\psi)]$ up to $R_*$. Stopped at any $t$, this integral equals
$$
 \int_{-\infty}^t H(A_0^2+K B_0^2)\,dt'-4H(t)\cos\psi(t),
$$
since $(H\cos\psi)'=H(A_0-\cos\psi)$. No jump term occurs at zero.

* Before zero $A_0=0$, $B_0=1$, giving cost $k(2+\eta c^2)$.
* On $[0,\delta]$ write $a_c=\arctan c$. Then $\int A_0^2 dt=a_c^2/\delta+o(1)\to2$, since $\cos\psi=O(c)$ and $\sin\psi=1+O(c^2)$. Also $|B_0|\le1+a_c^2/\delta\le4$ eventually, giving bend cost at most $8k$.
* On $[\delta,T]$, $A_0=2\rho/(y+c)$, $B_0=0$, $HA_0^2 dt=dy/c$ by substitution. This arc, including the terminal flux at $T$, gives
$$
 (Y-c)/c-(Y+c)^2/(c\sqrt{1+Y^2})=-3+o(1).
$$
* On the exit $0\le s=t-T\le1$, $c^4 H\to e^s/4$, $Y\psi\to(1-s)e^{-s}$ and $Y\psi'\to-(2-s)e^{-s}$ uniformly by (3). The centered splay is $A_0-2=O(c^4)$, the distance contribution is $O(c^2)$ after integration and the bend cost tends to $k(1-e^{-1})/4$. The remaining part up to $R_*$ is radial.

Consequently $\limsup J\le-1+(10+1/4)k<-0.98$. Also $\int^{R_*}_{-\infty} Hdt=O(c^{-4})$, since $H\lesssim \rho/c$, and $\int H[(A_0-2)^2+KB_0^2]dt=O(c^{-1})$ by adding back the distance term bounded by $C\int \rho E^2dt/c$.

To compare with (2), in the core $\mathcal L q=0$, $S_Z=h$ and $\mathcal LS=q(D'+D'')$. Therefore $|Z|\lesssim c^4$, $|S|\lesssim c^3$, $|\mathcal LS|\lesssim c^4 E/g^3\lesssim c$. Formula (1) gives a pointwise difference $O(c^4)$ between $A-2f_0$ and $A_0-2$. Its squared $H$-weighted norm is $O(c^4)$, so Cauchy–Schwarz controls the cross term by $o(1)$. The distance term differs by $O(c^6)$ pointwise using $u\cdot e=ff_0\cos P(1+SZ)$. The replacement $B_1=fB_0$ also costs $o(1)$. For $B_2$ the integrated cost is at most
$$
 C c^5\int \rho E^2 g^{-6}dt + C c^3\int \rho E^4dt=O(c).
$$
Finally $P_Z=0$ and $|C|\lesssim c$ in (1), so core twist contributes $o(1)$. The true core thus costs $J+o(1)$.

## 6. The transported transition costs only $O(\beta)$

In (4) the integration domain is equivalently $0<s<R_*$ and $-\infty<t<s$. The measure of (2) becomes $\eta e^t j(s)\,dt\,ds$. Any bound depending only on $s$ can therefore be integrated against **$\eta e^s j(s)\,ds$**. This step accounts for the entire part preceding $t=0$.

By (5)–(6), uniformly $|Z|\lesssim c^4$, $|S|\lesssim c^3$, $|\mathcal LS|\lesssim c$. From (1),
$$
 |A-2f_0|^2\lesssim 1+(j'/j)^2+\psi'(s)^2.
$$
The integral of the right side against $e^s j(s)\,ds$ is $O(m)$. Indeed $R_*=O(m)$, $\int e^s j'^2/j=O(m)$ since $\theta'^2/\theta$ is bounded near the endpoint, and $\int_0^{R_*}\psi'^2 ds=O(m)$ by (3). Thus splay costs $O(\eta m)=O(\beta)$. The negative distance term can be dropped for an upper bound.

For $B_1$ the expression $\cos\psi\,\psi'+\sin\psi$ vanishes on the arc, is bounded by four on the entry interval of length $O(c^2)$, and is $O(c^3)$ on the exit of length one. Its weighted bend cost is $O(\eta K(c^2+c^6))=O(\eta)$. The uniform bound $|B_2|\lesssim c$ suffices for cost $O(\eta K c^2 m)=O(\beta)$.

In the twist formula the terms after $-f^{-1}P_Z$ are $O(c)$ by $|\psi'|\lesssim1/c$. The principal term costs at most
$$
 C\frac{\lambda}{w^2\eta}
 \int_0^{T+1}\frac{e^s\psi'(s)^2}{j(s)}\,ds
 = C\eta \int_0^{T+1}e^{2s}\psi'(s)^2\,ds
 = O(\beta).
$$
Here the initial ramp costs $O(1)$ in the last integral, the arc integrand is $(1-e^{-2s})^{-1}$ and the exit costs $O(1)$. There is no reciprocal taper singularity because $\psi'=0$ beyond $T+1$. Bounding the square of a sum by twice the sum of squares completes the transition estimate.

## 7. Recovery and conclusion

In the recovery interval
$$
 S_Z=1-W'/\ell,\qquad
 \mathcal LS=(1-q)(W'+W'')+qW'(W'+\ell')/\ell .
$$
Indeed $\mathcal L q=-q(W'+\ell')/\ell$. We have $|\ell'|\le c$, $|W'|\lesssim\gamma c^3$, and (6) gives $|\mathcal LS|\lesssim \gamma c^4 E/g^3$. Since $P=0$, both $B_1$ and $C$ vanish. Using $|f-f_0|\le|S-Z|\le|W'|$ and $|S|\lesssim c$,
$$
 |A-2f_0|+\sqrt K|B_2|\lesssim \gamma c^3 E/g^3 .
$$
The measure here is $\rho\ell\,dt\,dq/w$. Dropping the negative term, the normalized cost is at most $C\gamma c^2\int \rho E^2 g^{-4}dt=O(\gamma)$ by (7).

Combining the three regions yields
$$
 \limsup_{c\downarrow0} X/(4\pi w)
 \le -0.98+C_1\beta+C_2\gamma
$$
with finite absolute constants. Fix $\beta,\gamma$ small enough for a negative right side. Every sufficiently large $K$ corresponds to $c=\sqrt{k/K}$. At $\lambda=\gamma^2\beta^2 c^{10}/m^2$ we have a strict competitor, so
$$
 \liminf_{K\to\infty}K^5(\log K)^2\kappa(K)
 \ge 4 k^5\gamma^2\beta^2>0 .
$$
This argument does not assign a numerical value to the final lower-bound constant or the onset in $K$.

## Sources and checks

The original question is [Bogdan Rubtsov, §8, question 3](https://doi.org/10.5281/zenodo.25564308). The comparison result and several ingredients of the proof are from [Xinglang Zhang and Zhiqing Cui, pinned proposal proof](https://github.com/DelicateNorman/hedgehog-twist-threshold/blob/70774755135a4982bf88b2db0134c1e0f4219fcd/proof.md), especially their §§3–11 and 14. The different transition (4) and the entry ramp (3) are the source of the rate improvement. For related minimality and symmetry results see [Bousquet and Lamy](https://arxiv.org/abs/2609.36972v1) and [Nguyen](https://arxiv.org/abs/2503.22599). Our competitor has nonzero azimuthal component, and no equivariance restriction is imposed on the definition of $\kappa$.

Run `python -B -I -X utf8 check.py` from this directory. This expert-review problem has no official checker. The diagnostics test the matching derivatives, transported-coordinate formulas, core flux, and scaling of the logarithmic integrals. The asymptotic argument above is analytic.
