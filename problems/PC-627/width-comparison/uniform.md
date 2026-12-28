# Uniform inverse moments without a scale cutoff

The estimates [Filter (1)–(2)](filter.md) hold at **all** radii $0<r\le1$ with a possibly smaller fixed $\delta>0$. The two strips in (1) must still satisfy $r\xi_i(s),r\xi_j(s)\ge1$. In particular for every $0<\gamma<\delta$,
$$
 \sup_{s\ \mathrm{large},\,x\ne0}
 \mathbb E_{P_{x,s}} A_s(w)^{-1-\gamma}<\infty .
$$
Consequently the normalized reverse mass of $0<d_s(w)\le r$ is $O(r^\delta)$ uniformly. We use the notation and results of [Filter §§1–3](filter.md). The new point is to charge small errors to the loss $1-g_f$ of a fixed narrow filter, avoiding a cost proportional to $\log s$.

## 1. Setup and the fixed filter

It suffices to prove the two-strip bound for $p_s$ as $r\downarrow0$ uniformly in admissible $s$. Put $b=\log(1/r)/20$, $\rho=r^{3/4}$. Choose $t_0$ by continuity so that
$$
 D_k=\log(\xi_k(s)/\xi_k(t_0)),\quad k=i,j,\qquad \max(D_i,D_j)=b.
$$
Indeed $s\ge1/r$ and $\xi_k(t_0)\gtrsim_J\sqrt{s}\,r^{1/20}\to\infty$ as in [Filter §4](filter.md). Integrals without limits run from $t_0$ to $s$ in $d\log t$. Use
$$
 n_k=\lceil 2r\xi_k(s)\rceil,\qquad
 f(w)=\prod_{k=i,j}(1-|w_k|/n_k)_+,\qquad
 \lambda_k=n_k/\xi_k(t)\in[2r,3r^{19/20}].
$$
Thus $f\ge1/4$ on the target rectangle. Take $0<\delta\le1/40$ to be fixed below and suppose $m_f(s)\ge r^{1+\delta}$. Write $m=m_f(t)$, $z=1-g_f(t)$. By [Filter (4)](filter.md), $m\ge r^{1+\delta}$ throughout and
$$
 z=\sum_u q(u)\left[1-\frac{(p*f)(u)}{m}\right]+\frac{F[f]}m,
 \qquad F[f]=\sum_{u,v}F_{uv} f(u-v).
 \tag{1}
$$
Each bracket and the full pairing $F[f]$ are nonnegative, although individual entries of $F$ need not be. Outside $U$ the two-coordinate plane bound in [Filter §4](filter.md) gives $(p*f)(u)\le C\lambda_i\lambda_j/\rho$. Dividing by $m$ gives $O(r^{3/20-\delta})=o(1)$. In particular
$$
 q(U^c)\le 2z,\qquad g_f\le q(U)+o(1)z .                       \tag{2}
$$
All $o(1)$ terms tend uniformly to zero as $r\downarrow0$ with fixed auxiliary constants.

## 2. Displacements inside the narrow region

We show
$$
 \sum_{u\in U} q(u)d_*(u)^2\le C\rho z .                       \tag{3}
$$
For the $i$th coordinate write $n=n_i$, $\xi=\xi_i(t)$,
$$
 a(l)=\sum_{v_i=l}p(v)(1-|v_j|/n_j)_+,\qquad
 B(h)=\sum_l a(l)(1-|l-h|/n)_+ .
$$
Setting the transverse shift to zero increases the convolution by coordinate monotonicity and the interval rearrangement in [Domination §3](../thermal-weight/domination.md). Thus $(p*f)(u)\le B(|u_i|)$, $B(0)=m$.

The sequence $a(l)$ is even, nonincreasing and log-convex on nonnegative integers, with $a(l+d)\le e^{-d/\xi}a(l)$ for $l,d\ge0$. Indeed take matching spin sums over intervals of length $n_j$ along $j$ and length $M$ along the third axis in two transverse layers. Divide their correlation by $t n_j M$ and let $M\to\infty$ by summability. The overlap factors give exactly $a(l)$. Reflected Cauchy–Schwarz through site and bond planes gives log-convexity as in [Planes §2](../fixed-ratios/planes.md). The full plane upper bound then bounds every successive ratio by $e^{-1/\xi}$.

For integers $0\le h\le n/4$ direct differencing gives
$$
 n[B(h)-B(h+1)]
 =\sum_{l=-h}^{h}a(l)-\sum_{l=n-h}^{n+h}a(l)
 \ge (1-e^{-n/(2\xi)})\sum_{l=-h}^{h}a(l).
$$
The last sum is at least $(2h+1)B(0)/(2n+1)$ by monotonicity. Since $n/\xi\le1$, summing through $h=H-1$ gives
$$
 1-B(H)/B(0)\ge cH^2/(n\xi)\qquad(1\le H\le 4n).
$$
For $H>\lfloor n/4\rfloor+1$ in this range, use just the first $\lfloor n/4\rfloor+1$ terms and monotonicity of $B$ by interval rearrangement, decreasing $c$ by an absolute factor. For $H>4n$ shift the triangular sum by $H$ and apply the ratio bound to obtain $B(H)\le e^{-(H-2n)/\xi}B(0)$. Hence whenever $H/\xi\le\rho$,
$$
 1-B(H)/B(0)\ \ge\ c (H/\xi)^2/\rho,
$$
using $n/\xi\le\rho$ at small $r$. Use also the other axis and (1) to prove (3).

## 3. The vector average inside the narrow region

The second estimate we need is
$$
 \left\|\sum_{u\in U}p(u)y_u\right\|^2=o(1)z.                  \tag{4}
$$
Write $\pi u=(u_i,u_j)$, $Q=\{0,\ldots,n_i-1\}\times\{0,\ldots,n_j-1\}$. Autocorrelation of the rectangle gives
$$
 F[f]=\frac1{|Q|}\sum_{l\in\mathbb Z^2}
    \left\|\sum_{u:\,l\in\pi u+Q}p(u)y_u\right\|^2 .
$$
Use $R=\pi U+Q$ and sum the inner vectors over $l\in R$, dividing by $|Q|$. By Cauchy–Schwarz the squared norm of the result is at most
$$
 \frac{|R|}{|Q|}F[f]\le C\frac{\rho^2}{\lambda_i\lambda_j}\,m z
       \le C\frac{\rho^2}{r}\,z .
$$
Here $\rho\xi_k(t)\ge n_k$ and the plane maxima give $m\le2\min(\lambda_i,\lambda_j)$. The resulting vector includes the full sum in (4) plus terms outside $U$ with coefficients between zero and one times $p(u)y_u$. They have $d_*(u)\le2\rho$ and total squared norm at most $p(d_*\le2\rho)q(U^c)\le C\rho z$ by the plane bound and (2). This proves (4).

## 4. Two smooth axial filters

In [Filter §§2–3](filter.md) now take the adaptive axial filters
$$
 c_{k,h}(w)=\exp[-w_k^2/(h\xi_k(t))^2],\qquad h_0\le h\le1,\quad k=i,j.
$$
They are positive definite by the Gaussian Fourier integral. Write $m_{k,h},g_{k,h}$ for their masses and responses. The estimates $ch\le m_{k,h}\le3h$ follow by the same plane lower bound and the integral upper bound $1+\sqrt{\pi}h\xi_k(t)$ on the Gaussian sum. Thus the averaging argument [Filter (9)](filter.md) applies unchanged. The two-step estimate in the proof of [Filter (8)](filter.md) also holds since these filters are at least $e^{-1}$ on the same strips.

For either filter $c=c_{k,h}$, write $Z_S=\sum_{u\in S}p(u)y_u\otimes v_u$ for unit Gram vectors $\langle v_u,v_v\rangle=c(u-v)$. Then $F[c]=\|Z_{\mathbb Z^3}\|^2$ and
$$
 \|Z_U\|\le\left\|\sum_{u\in U}p(u)y_u\right\|
 +\left[\sum_{u\in U}q(u)\|v_u-v_0\|^2\right]^{1/2}
 =o(1)\sqrt z
$$
by (3)–(4) and $\|v_u-v_0\|^2\le2d_*(u)^2/h_0^2$. Since $\|Z_{U^c}\|\le\sqrt{q(U^c)}$, the contribution to $F[c]$ of pairs with at least one endpoint in $U$ is $o(1)z$ in absolute value. On all such pairs, including $U^2$, the product part of $D$ contributes at least $\sum_{u\in U}q(u)(p*c)(u)$. By evenness and a uniform second derivative bound on the scaled Gaussian, $(p*c)(u)\ge m_{k,h}-C_{h_0} d_*(u)^2$. Using (3), and retaining also pairs in $A^2$, gives
$$
 g_{k,h}\ge q(U)-o(1)z+
 \frac{\sum_{u,v\in A}D_{uv}c_{k,h}(u-v)}{m_{k,h}}.
 \tag{5}
$$
In the two-step estimate for this last term summed over the axes, the squared mean on $A$ is bounded by $2\|\sum_{U}p(u)y_u\|^2+2q(E)$ by centering. Thus for the same fixed large $B$ defining $A,E$ and some $0<\theta\le1$ independent of $h_0$,
$$
 (g_{i,h}+g_{j,h})/2
 \ge q(U)-o(1)z+\theta[q(A)-4q(E)] .                           \tag{6}
$$
Here $p(A)\ge1/2$ by the plane tail and $p(U)=O(\rho)$. Choose $B$ first so $\int q(E)\le b/32$ by [Filter (5)](filter.md), then $\eta=\theta/100$, then $h_0$ for [Filter (9)](filter.md).

## 5. Closing the estimate

By the initial plane maximum, the assumed final mass and (1),
$$
 \int z=\log(m_f(t_0)/m_f(s))
 \le \min(D_i,D_j)+20\delta b+\log6=O(b).
$$
Thus every integrated $o(1)z$ costs $o(b)$. Averaging (5) over $\log h$ as in [Filter §3](filter.md) and using the axis attaining $b$ gives $\int q(U^c)\ge(1-\eta)b-o(b)$. Consequently $\int[q(A)-4q(E)]\ge b/2$ at small $r$. Now average (6), use (2), and apply [Filter (9)](filter.md) to both axes. The result is
$$
 \int z\ge (1-\eta)(D_i+D_j)/2+\theta b/2-o(b)
        \ge \min(D_i,D_j)+\theta b/4.
$$
This contradicts the upper bound for $\delta=\theta/160$. It proves the strip bound for the row, and for the remaining laws by [Domination (4)](../thermal-weight/domination.md).

The shell argument in [Filter §5](filter.md) now applies starting at any $0<r\le1$ since $\delta<5/98$. For the higher moment, $1/A_s(w)\le1+2/d_s(w)$ off zero. Sum the inverse distance bound on successive dyadic shells below one with the extra factor $d_s(w)^{-\gamma}$, and use the constant bound above one. This proves the claim. No estimate here identifies the normalizing constants of two distinct shapes.
