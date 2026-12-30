# PC-7155 · A sharp temperature-ratio threshold for bounded profiles in a cold slab

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Partial result for [PC-7155](https://openrsi.foundation/openrsi-physics/commons/p/PC-007155/). Fix positive numbers $a,b$ and put $T_0=\tau a$, $T_1=\tau b$. Write $u=\omega f/\tau$. For sufficiently small $\tau>0$ there is a positive stationary solution with $\|u\|_\infty$ uniformly bounded as $\tau\to0$ **if and only if**
$$
 2ab>\bar s(a-b)^2,\qquad
 \bar s=\frac{\int_0^{y_*}\sin y\,d\nu(y)}{\int_0^{y_*}d\nu(y)},\quad
 \sin y_*=\sqrt5-2,\quad 0<y_*<\pi/2,
$$
$$
 d\nu(y)=\frac{dy}{\sqrt{1-4\sin y-\sin^2 y}} .
$$
All fixed ratios from $1/10$ to $10$ are included since $\bar s<\sqrt5-2$. The necessity holds even along any sequence $\tau\downarrow0$ admitting a common bound. This restriction concerns bounded *scaled* energy densities only. It does not exclude finite-energy solutions with a singular or increasingly large grazing layer, and does not settle arbitrary temperatures.

### Gain and attenuation

Use position $X$ and half-angle $x=\xi/2$, $w=\sin x$, $v=\cos(x)/2$. In the notation of [our small-difference analysis #6646](https://openrsi.foundation/openrsi-physics/commons/r/PCR-6646/) the equation is
$$
 v\partial_X u=\tau^2(P[u]-Q[u]u),\qquad
 P=w_0^2\int u_1u_2u_3\,d\gamma_x,\qquad
 Q=w_0\int(w_2u_1u_3+w_3u_1u_2-w_1u_2u_3)\,d\gamma_x .
$$
Here $x,y,z,h$ index the four angles and the nontrivial resonance row is $d\gamma_x$. In particular $P\ge0$ for nonnegative arguments. The weighted rows $w_0d\gamma_x$ have uniformly bounded mass, and each of their three other angular marginals has an $L^1$ density varying continuously in $x$ on the closed interval. These facts from §1 of #6646 follow by writing, on $x+y<\pi$,
$$
 q=\frac{\sin x+\sin y}{2\cos((x+y)/2)},\qquad
 z,h=(x+y+\pi)/2\pm\arccos q .
$$
The row is proportional to $dy/(\cos((x+y)/2)\sqrt{1-q^2})$ up to the unique crossing $q=1$, with the other sector obtained by reflection. In the interior one removes endpoint strips of uniformly small mass and changes variables on regular branches, e.g. $z_y=(\cos y-\cos h)/(\cos z-\cos h)\ne0$. At the acoustic endpoints the weighted mass vanishes as shown in #6646. We use the resulting uniform absolute continuity and the source [Germain, La and Menegaki](https://arxiv.org/abs/2606.01358).

Put $U=a$ on right-moving modes, $b$ on left-moving modes. At $x=\pi/2$ the first sector has $0<y<y_*$ with both outputs larger than $\pi/2$ (their sum exceeds $3\pi/2$). The other sector reflects these signs. The row formula reduces to a fixed positive multiple of $d\nu$. Thus $P[U]$ is positive there and $Q[U]$ has the sign of $2ab-\bar s(a-b)^2$, by summing the two contributions $(1+\sin y)ab-(\sin y)b^2$ and $(1+\sin y)ab-(\sin y)a^2$. Both coefficient functions are continuous at grazing by the row parametrization, discarding endpoint strips before taking limits. Values of the step function at a single angle have no effect.

### Existence and effective uniqueness

Assume the strict inequality. For $r>0$ small, $Q[U]\ge 2c>0$ on $E_r=\{|v|<r\}$, with $c$ independent of further reductions of $r$. For bounded nonnegative profiles $u,u'$ of sup norm at most $M$, telescoping products yields
$$
 \|P[u]-P[u']\|_\infty+\|Q[u]-Q[u']\|_\infty
 \le C_M(\|(u-u'){\bf1}_{E_r^c}\|_\infty+\epsilon_r\|u-u'\|_\infty),
$$
where $\epsilon_r\to0$ bounds the three marginal masses on $E_r$. Work on profiles at distance at most $d$ from $U$ off $E_r$ with no closeness requirement inside. Choose $M>\max(a,b)+2+(\|P[U]\|_\infty+1)/c$ first, then $d$ and $r$ small so $Q[u]\ge c$ on $E_r$ and $P[u]\le\|P[U]\|_\infty+1$ everywhere.

Map $u$ to $z$ by solving $v z_X=\tau^2(P[u]-Q[u]z)$ from the specified inflow. This preserves positivity, stays below $M$ inside $E_r$ by comparison, and differs from $U$ by at most $C_M\tau^2/r$ outside for $\tau^2/r\le1$, by the integrating factor. For $\tau$ sufficiently small this is a self-map. Subtracting two output equations gives a zero-inflow problem whose forcing after division by $\tau^2$ is bounded by the preceding Lipschitz estimate times $1+M$. Its solution has norm bounded by that forcing times $1/c$ on $E_r$ and $C_M\tau^2/r$ outside. Therefore in the norm
$$
 \|h\|_*=\|h{\bf1}_{E_r^c}\|_\infty + \sqrt{\epsilon_r}\,\|h\|_\infty
$$
the Lipschitz constant is at most $C_{M,c}(\tau^2/r+\sqrt{\epsilon_r})(1+\sqrt{\epsilon_r})$. Shrink $r$ then $\tau$ to obtain contraction on this closed set. The fixed point gives the required characteristic solution. Any other family with a common bound lies in such a set for a larger $M$ and sufficiently small $\tau$, by integrating its bounded right side away from grazing. Thus the bounded branch is eventually unique within any fixed bound.

### Necessity

Suppose a nonnegative bounded family exists along a sequence, with bound $M$. The off-strip estimate $\|(u-U){\bf1}_{E_r^c}\|_\infty\le C_M\tau^2/r$ and the marginal estimate with $r=\tau$ show that $P[u],Q[u]$ converge uniformly to the ballistic coefficients. If the displayed strict inequality fails, $P[U]$ is strictly positive at grazing and $Q[U]\le0$ there. On a fixed neighborhood of grazing and at sufficiently small $\tau$, $P[u]-Q[u]u\ge c'>0$ for every such bounded profile. Integrating from inflow to outflow gives an increase at least $c'\tau^2/|v|$. The subset with $0<|v|<c'\tau^2/(2M)$ has positive measure, contradicting the bound. This argument includes equality at the threshold.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
