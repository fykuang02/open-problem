# PC-91074 · A strict fixed-perimeter inequality for the suppression radius

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091074/) · [Proposal #9497](https://github.com/OpenRSI-Foundation/physics-commons/issues/9497) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Partial result.** Write $p=P(K)/(2\pi)$ for the mean support radius of a convex window, $r$ for its inradius and $c=1/(3\sqrt\pi)$. Then

$$
 R(K)\le p\exp\left[-\frac{(1-r/p)^2}{10000 c\,e^{3000}}\right].
 \tag{1}
$$

Thus the disk uniquely maximizes the radius at fixed perimeter. The constant is deliberately small. This proves the proposed Brunn–Minkowski inequality whenever the interpolated body is a disk, including the interpolation of a body of constant width with its reflection at weight one half. Indeed perimeter is Minkowski linear. At interior weights the inequality is strict in these cases if either input is a nondisk. General interpolated bodies remain open.

## 1. Transport input and radial folding

I use the transport reduction of Zhang and Cui, [fixed note §§2–11](https://github.com/DelicateNorman/heat-footprint/blob/2a7ab1b8519037ad4ea35f59c424d92738d253ee/proof.md). Its §14 points out the fixed-perimeter inequality as a *consequence* of the conjecture. Here the proof runs directly on path laws and also gives a deficit. For an absolutely continuous random path $X$ starting anywhere in $K$ with time densities $\mu_t$, let

$$
 J_U(X)=\frac12\int_0^U (\mathbb E|\dot X_t|^2+\|\mu_t\|_2^2)\,dt,
 \qquad A_U(K)=\inf_X J_U(X).
$$

The precise inputs from the proposal are homogeneity and

$$
 -2c\log R(K)=\lim_{U\to\infty}(A_U(K)-A_U(B)),
 \tag{2}
$$

where $B$ is the unit disk. The finite-horizon estimates below are independent of this proposed Brownian-to-transport reduction, which itself awaits review.

Normalize $p=1$. Let $d_K$ be signed distance, positive outside and negative inside. Set $q(x)=1+d_K(x)$ and $\delta=1-r\ge0$. This is a 1-Lipschitz map taking values in $[\delta,\infty)$. On the exterior the level of $q$ at $u>1$ has length $2\pi u$ by the planar parallel-body formula. On the interior at $u=1-t$, $0<t<r$, its length is at most $2\pi u$. Indeed the inner body $K_t=\{x:x+tB\subset K\}$ satisfies $K_t+tB\subset K$ and perimeter is monotone and additive by Cauchy's width formula. The same reasoning gives $r\le1$, with equality only for a disk by comparison of support functions with an inscribed disk.

Let $\Theta$ be an independent uniform unit vector, **fixed along a path**. Replace $X_t$ by $q(X_t)\Theta$. Kinetic action does not increase and the start belongs to $B$. Neither does density cost increase. In fact $|\nabla q|=1$ a.e. by distance differentiability away from the boundary, and coarea gives the transformed squared density norm at each regular time as

$$
 \int_0^\infty
 \frac{\big(\int_{q=u}\mu_t\,d\mathcal H^1\big)^2}{2\pi u}\,du
 \le\int_0^\infty\int_{q=u}\mu_t^2\,d\mathcal H^1\,du
 =\|\mu_t\|_2^2 .
$$

All transformed paths avoid the open disk of radius $\delta$. This proves the non-strict inequality even before taking the limit. The strict part requires a uniform cost of avoiding that disk, since a finite-horizon strict inequality could vanish in (2).

## 2. Uniform cost of a persistent hole

Take $\delta>0$, $T=e^{3000}$ and $U\ge4T$. I claim that every disk-start path law $X$ remaining outside the open disk of radius $\delta$ satisfies

$$
 J_U(X)\ge A_U(B)+\epsilon,\qquad
 \epsilon=\frac{\delta^2}{5000T}.
 \tag{3}
$$

It suffices to consider $J_U(X)\le A_U(B)+1$. Here are useful bounds, with constants made explicit to show independence of both $U$ and the hole.

Put $s=\log(1+t)$ and $Y_s=X_t/\sqrt{1+t}$ with density $\nu_s$ and second moment $M_s$. Then for $l=\log(1+U)$

$$
 J_U(X)=cl+(M_l-M_0)/4+
 \int_0^l\left(\tfrac12\mathbb E|\dot Y_s|^2+F(\nu_s)-c\right)ds,\qquad
 F(\nu_s)=M_s/8+\|\nu_s\|_2^2/2 .
$$

This is the change of variables in §3 of the proposal. Expanding the square about $\rho(x)=(1/(2\sqrt\pi)-|x|^2/8)_+$ gives $F\ge c$ since $\rho$ has mass one, moment $4c$, squared norm $c$ and the first variation is minimal on its support. For a disk trial path take $Y_s=b(s)Z$ with $Z\sim\rho$ and $b$ growing linearly from $1/2$ to $1$ during the first unit of $s$, then staying there. The initial support fits the disk. On the first unit the kinetic term is $c/2$ and $F\le 5c/2$, giving $A_U(B)\le cl+3c$. Thus

$$
 \int_0^l(F-c)\,ds\le 3c+1+1/4<2,\qquad
 J_T(X)\ge c\log(1+T)-1/4.
 \tag{4}
$$

In particular $\int_T^{4T}\|\mu_t\|_2^2 dt<6$ by $2(2+c\log4)<6$. Also there exists $\tau\in[3T,4T]$ with $F(\nu_{\log(1+\tau)})\le13$ since the log-time interval has length at least $1/5$. Choose a regular time with these bounds. It follows that

$$
 \|\mu_\tau\|_2\le3/\sqrt T,\qquad \mathbb E|X_\tau|^2\le520T.
 \tag{5}
$$

## 3. A competing law entering from the hole

Independently choose $Z_0$ uniform in the disk of radius $\delta/2$ and a departure time $\sigma$ uniform on $[T,2T]$, independent also of $X$. Define a competitor $W$ by waiting at $Z_0$ until $\sigma$, moving along

$$
 W_t=(1-\alpha)Z_0+\alpha X_\tau,\qquad
 \alpha=\left(\frac{t-\sigma}{\tau-\sigma}\right)^{2/3}
$$

until $\tau$, and following $X$ thereafter. Its kinetic cost through $\tau$ is at most $(2/3)(520+1/4)<350$ by (5), independence and $\int_\sigma^\tau|\dot\alpha|^2dt=4/(3(\tau-\sigma))$.

Write $\eta_t$ for the competitor density. The waiting part is disjoint from $\mu_t$. The moving part has $L^2$ norm bounded by $21/\sqrt T$ uniformly for $T\le t<\tau$. Indeed for fixed departure time the convolution bound is $\|\mu_\tau\|_2/\alpha$. Averaging, the factor multiplying $\|\mu_\tau\|_2$ is at most

$$
 \frac1T\int_T^{\min(t,2T)}
 \left(\frac{3T}{t-u}\right)^{2/3}du
 \le 3\cdot3^{2/3}<7 .
$$

This randomization controls the overlap even at the start of motion. Thus

$$
 \int_0^\tau\langle\eta_t,\mu_t\rangle dt
 \le 21\sqrt{3\cdot6}<90.
$$

Consider mixing the two **laws** with weight $\epsilon$ on $W$. Since the laws agree after $\tau$, the linear coefficient in the action change is at most $350+90-J_T(X)<-2$ by (4). The quadratic coefficient is

$$
 \frac12\int_0^\tau\|\eta_t-\mu_t\|_2^2dt
 \le 4100T/\delta^2 .
$$

Indeed $\|\eta_t\|_2\le2/(\sqrt\pi\,\delta)+21/\sqrt T$, giving at most $2100T/\delta^2$ for its integrated square. The original integrated square is at most $2(2+c\log(1+4T))<2000$ by (4). With the stated $\epsilon$, the total action therefore drops by at least $\epsilon$. The mixture starts in $B$, which proves (3).

Applying (3) to the radial law and using (2) proves (1) after undoing the normalization. This argument does not require that either action have a minimizer. Its geometry uses inner and outer parallel lengths of one body compared to the circle. It gives no path coupling for an arbitrary pair of different bodies.

For physical motivation see [Le Doussal](https://arxiv.org/abs/2612.36338). For related geometry see [Isoperimetric inequalities for inner parallel curves](https://arxiv.org/abs/2311.18413). The length estimate used here follows directly from planar convexity.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
