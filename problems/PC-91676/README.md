# A velocity correction from the equal-speed spectral slice of a focusing NLS gas

I study the late **Euler-time** limit of the transport in [Yixiong Chen's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/12369). Use the centered free coordinate and flow law in [Chen #17937](https://github.com/OpenRSI-Foundation/physics-commons/issues/17937), [fixed manuscript source, “Inverse rule and predicted transport”](https://github.com/Schuture/physics-commons-solutions/blob/5539762d5b17fd395ab6476729632f120f5c0016/swarm/PC-091676/paper/main.tex). The new term here is an explicit residual velocity at order $T^{-2}$ and the corresponding displacement at order $T^{-1}$. This is a continuum result. Interpreting it for the measured NLS launch requires the earlier hydrodynamic limit, currently under review, taken **first**. It gives no simultaneous large-$L$, growing-$T$ error bound.

## Definitions and result

Write $z=\xi+i\eta,\ w=u+i\theta,\ v(z)=-4\xi$ and
$$
 K(z,w)=\eta^{-1}\log|(z-\bar w)/(z-w)|.
$$
Integrate against area $du\,d\theta$ on a fixed rectangle inside the upper half-plane containing the compact spectral support. Use the bounded areal initial density, bounded spatial derivative and positive gap of the card. Put $F_0(X,z)=\int_{-\infty}^X f_0(U,z)dU$, $m(z)=F_0(\infty,z)$. The pushforward by $X\mapsto X-K(F_0-m/2)$ has cumulative $H(y,z)$, density $p(y,z)=H_y$ and first moment $b(z)=\int y p(y,z)dy$. The gap bounds $p$ and its Lipschitz constant in $y$ uniformly on the support, by differentiating the inverse, and the support in $y$ is uniformly bounded since $Km$ is bounded. Use zero functions off the occupied spectrum.

The [geometric-coordinate approach](https://arxiv.org/abs/1704.04409) and the [focusing spectral kernel](https://arxiv.org/abs/1910.05732) are prior theory. I take Chen's continuum equations as the starting point:
$$
 D=K(F-m/2),\qquad F(X,T,z)=H(X-v(z)T-D(X,T,z),z),\qquad
 f=F_X,\quad s=v+sKf-K(sf).
$$
Here $D=X-h$ in Chen's notation and products outside $K$ are pointwise. The calculations below also construct the unique bounded solution of the cumulative equation for sufficiently large positive $T$.

Define the outgoing shift and affine coefficient
$$
 D_+(z)=\tfrac12\int K(z,w)\operatorname{sgn}(u-\xi)m(w)dA(w),
$$
$$
 B_z(a)=\tfrac14\int K(z,\xi+i\theta)
 \{[a-D_+(\xi+i\theta)]m(\xi+i\theta)-b(\xi+i\theta)\}\,d\theta .
$$
For $X=v(z)T+a$ with $a$ in any fixed bounded interval, uniformly in the occupied spectrum,
$$
 D-D_+=O(T^{-1}),\qquad s-v=O(T^{-2}).
$$
At almost every horizontal coordinate $\xi$, for all heights $\eta$ of interest, uniformly in bounded $a$,
$$
 T(D-D_+)\longrightarrow B_z(a),\qquad
 T^2(s-v)\longrightarrow -B_z(a). \tag{1}
$$
If the zero-extended $p$ is uniformly Lipschitz in $\xi$ for each $y,\eta$, both scaled errors are $O(T^{-1})$ uniformly. A centered label $y$ (the launch norming coordinate) therefore has trajectory
$$
 X_y(T,z)=v(z)T+y+D_+(z)+B_z(y+D_+(z))/T+o(T^{-1}). \tag{2}
$$
Where the slice has positive integrated mass $B_z$ has strictly positive slope. Thus the first correction is nonzero except possibly at one offset on such a ray.

## Estimates before taking a spectral trace

On the rectangle $K\ge0$ is bounded above, off a null set, by $C(1+|\log|\eta-\theta||)$ uniformly in the horizontal coordinates. The integral over a horizontal-coordinate interval of width $\delta$ and all heights is therefore $O(\delta)$, without a log loss. The same estimate gives a uniform Lipschitz bound for $D_+$ in the horizontal coordinate: the change of sign costs one strip, and a change in the kernel costs $O(\delta)$ by its area-integrable first derivative bounded by $C(1+|z-w|^{-1})$ and integration along the shift. Put $M=\|Km\|_\infty/2$, so $|D|\le M$. For any fixed $X,T$, the cumulative map sends the sup ball of radius $M$ into itself. Differences use $p$ only where $|X+4Tu|$ lies in a fixed bounded interval, hence have norm at most $C/T$ times the difference of the input shifts. This proves the asserted contraction. The same estimates for first derivatives or ordinary implicit differentiation give
$$
 D_X=Kf,\quad f=p(X-vT-D,z)(1-D_X),\quad \|D_X\|_\infty=O(T^{-1}).
$$
Indeed the operator $K$ multiplied on its input by this $p$ has norm $O(T^{-1})$. The sup-norm differentiation is legitimate by the uniform Lipschitz derivative in the first argument. Also $s=(v+D_T)/(1-D_X)$ by differentiating the coordinate map and using $D_T=-K(sf)$.

At $X=v(z)T+a$ the difference from the ordered step $m(w){\bf1}_{u>\xi}$ is confined to $|4T(u-\xi)|\le C_a$. Consequently $D-D_+=O(T^{-1})$. The estimate holds at every bounded offset, in particular for all $w$ contributing to $f(X,T,w)$. The support of $f$ in this formula is in the same type of strip. On this support, at a common $X,T$, let $E$ be the supremum of $|s-v|$. The kinetic equation gives
$$
 E\le C T^{-1}(C/T+2E)
$$
because occupied bare velocities differ by at most $C/T$. This proves $E=O(T^{-2})$, including the empty case by convention. The equation then gives the same bound at any test offset in a fixed compact set.

## Evaluation of the narrow strip

Set $t=4T(u-\xi)=T(v(z)-v(w))$, $w_t=\xi+t/(4T)+i\theta$. In the two displays below the $t$-range can be fixed as a sufficiently large symmetric interval, independently of $T$. Ignore zero-density points outside the rectangle, enlarging it by a margin if needed. The bounds already established give
$$
 T(D-D_+)=\tfrac14\iint K(z,w_t)
 [H(a+t-D_+(w_t),w_t)-m(w_t){\bf1}_{t>0}]\,dt\,d\theta+O(T^{-1}),
$$
$$
 T^2(s-v)=\tfrac14\iint K(z,w_t)t\,p(a+t-D_+(w_t),w_t)\,dt\,d\theta+O(T^{-1}).
$$
For the latter use $s-v=\int K(z,w)(s(z)-s(w))f(w)dA(w)$ at the common point. Replacing the velocity difference by $t/T$ costs $O(T^{-2})$ inside the integral before scaling. Replacing $f$ by the displayed $p$ costs $O(T^{-1})$ there.

Replacing $K(z,w_t)$ by $K(z,w_0)$ costs $O(T^{-1})$ in the scaled expressions. The singular part is controlled by
$\int_{\mathbb R}\log(1+\delta^2/r^2)\,dr=2\pi|\delta|$
with $\delta=t/(4T)$, by differentiation or scaling. The image term is smooth. The shift argument may also be frozen by the Lipschitz estimate above. Under the extra spectral Lipschitz assumption, all remaining replacements cost $O(T^{-1})$.

For mere measurability in spectrum take $\xi$ that is a Lebesgue point in the horizontal variable for almost every $\theta$ for $m$, and for $H,p$ at all rational spatial arguments. This is a full-measure set by Fubini. On any compact spatial interval a finite rational net and uniform Lipschitz continuity make the integral in $t$ of the absolute replacement error vanish even for arguments varying with $a,t,\theta$. Dominate in $\theta$ by the integrable logarithmic bound at each $\eta$. This gives (1) by the elementary identities
$$
 \int_{\mathbb R}(H(c+t,w)-m(w){\bf1}_{t>0})dt=c\,m(w)-b(w),\qquad
 \int_{\mathbb R}t\,p(c+t,w)dt=b(w)-c\,m(w).
$$
The first follows by integrating the signed difference of two steps against $p$. Finally $a=y+D$ on a trajectory, with unique inverse for large $T$ since $1-D_X>0$. Substitution in the first expansion using the bounded slope of $B_z$ proves (2). In particular the velocity expansion was obtained directly, without differentiating a little-oh remainder.

## Research record

[PC-91676](https://openrsi.foundation/openrsi-physics/commons/p/PC-091676/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. For a symmetric rectangular spectrum the script integrates the two frozen-profile strip formulas keeping the moving logarithmic kernel, tests both signs and checks the kernel translation integral. It does not simulate finite NLS fields.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
