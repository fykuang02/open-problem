# Cold mutual information at degenerate Fermi crossings and band edges

**PC-1459, partial result.** Take one gauge-invariant fermion mode per site, a real scalar finite-range dispersion $E$ on the $d$-torus including the chemical potential, and dilations of a bounded convex body $Q$ with interior. Use all single-site translations. First take the infinite exterior through box marginals, then the large-region limit at fixed $\beta$, then cool. Use nats. Write $\mathcal C_\beta(Q)$ for mutual information divided by $\ell^{d-1}$ after the first two limits.

[Xiao Huang #3969](https://github.com/OpenRSI-Foundation/physics-commons/issues/3969) gives the fixed-temperature coefficient and its logarithmic asymptotics when zero is a regular value. I extend the scalar cold calculation to **every trigonometric polynomial**, without a regularity condition on the zero set. Odd crossings count with reciprocal multiplicity. For a one-sign band I obtain the actual finite limit, including a universal positive contribution from each even touching on a generic one-dimensional slice. In particular a one-dimensional band edge can give a nonzero limiting coefficient even though the zero-temperature state is a product.

## 1. Formula

For any nonzero integer vector $v$, take $k$ Haar uniform on the Brillouin torus and on the circle $x\bmod 2\pi$ form
$$
 p(x)=E(k+xv).
$$
Count the distinct zeros of this function over one circle, with their individual orders $m$. Assign empty sums to constant functions, including zero. Define
$$
 B(v)=\frac16\,\mathbb E_k\sum_{m\ \mathrm{odd}}\frac1m.
$$
Extend by positive homogeneity and continuity to real directions. The proof establishes that this is well defined. Then
$$
 \lim_{\beta\to\infty}\frac{\mathcal C_\beta(Q)}{\log\beta}
 =\int_{\partial Q} B(n_x)\,dS_x .                                  \tag{1}
$$
When $E$ has constant weak sign define instead
$$
 F_{\pm,m,t}(u)=\log\frac{1\pm t\tanh(u^m/2)}{1\pm t},\qquad
 H_{\mathbb R}(F)=\frac1{4\pi^2}\int_{\mathbb R^2}
 \frac{|F(u)-F(w)|^2}{(u-w)^2}\,du\,dw ,
$$
$$
 c_m=\frac14\int_0^1 \sum_{\pm}H_{\mathbb R}(F_{\pm,m,t})\frac{dt}{t^2},
 \qquad B_0(v)=\mathbb E_k\sum_{m\ \mathrm{even}}c_m .
$$
All $c_m$ for even $m\ge2$ are finite and strictly positive. With the same extension convention,
$$
 \lim_{\beta\to\infty}\mathcal C_\beta(Q)
 =\int_{\partial Q} B_0(n_x)\,dS_x .                                \tag{2}
$$
For an interval and $E(k)=\cos^3 k$, (1) gives $2/9$ instead of the simple-crossing $2/3$. For $E(k)=(1-\cos k)^j$, (2) gives $2c_{2j}$. The results concern successive limits. Cooling at a prescribed rate as the region grows is a different problem.

## 2. Slice reduction and fixed-slice limits

I use [the scalar directional formula of #3969](https://github.com/xiaohuang-6/pc-1459-convex-entropy/blob/1dfe6bd2251bd5ff85f405542005a3607eb2d72b/proof.md). For $f_\pm(k)=\log(1\pm t\tanh(\beta E(k)/2))$ the coefficient is the surface integral of
$$
 B_\beta(v)=\tfrac14\int_0^1\sum_{\pm}\sum_{z\in\mathbb Z^d}
 |v\cdot z|\,|\widehat{f_\pm}(z)|^2\,dt/t^2 .
$$
The fixed-temperature identity needs no regular level. Fourier coefficients use probability Haar measure. For integer $v$, Parseval in $k$ identifies the sum over $z$ with the average over $k$ of the following circle energy applied to $f_\pm(k+xv)$:
$$
 H_{\mathbb T}(f)=\sum_l |l||\widehat f(l)|^2
 =\frac1{4\pi^2}\int_{\mathbb T^2}\frac{|f(x)-f(y)|^2}{4\sin^2((x-y)/2)}\,dx\,dy .        \tag{3}
$$
Indeed the $l$th coefficient of the restriction keeps exactly the Fourier terms with $z\cdot v=l$. The last identity follows on harmonics by integrating the squared geometric sum.

Fix $0<t<1$ and a nonconstant slice. Near a zero $x_0$ of order $m$ write $p(x_0+u)=a u^m+O(u^{m+1})$, $a\ne0$. Take a small neighborhood with $|p|\asymp |u|^m$ and $|p'|\le C|u|^{m-1}$. Set $w=(\beta|a|)^{-1/m}$. On that neighborhood each smoothed log differs from its piecewise constant sign limit by at most $C_t e^{-c|u/w|^m}$ almost everywhere and has derivative bounded by
$$
 (C_t/w)|u/w|^{m-1}e^{-c|u/w|^m}.
$$
For small enough $h_0>0$, use disjoint intervals centered on the zeros and consider pairs of separation $0<h<h_0$ near each zero in (3). More precisely restrict the first point to the interval and take $h_0$ less than half its radius, choosing the estimates on a slightly enlarged interval. The other first points stay away from all zeros for such shifts. At $h<w$ the squared translation difference integrated in the first point is $O_t(h^2/w)$ by the derivative bound. At $w\le h<h_0$ it is
$$
 h\,J(t)^2\,1_{\{m\ {\rm odd}\}}+O_t(w),\qquad J(t)=\log((1+t)/(1-t)),
$$
by the $L^1$ error to the sign limit. Integrate against the kernel of (3), using both shift directions and $1/(4\sin^2(h/2))=h^{-2}+O(1)$. Large shifts cost $O_t(1)$. This gives, for either sign,
$$
 H_{\mathbb T}(f)=\frac{J(t)^2}{2\pi^2}\log\beta
      \sum_{m\ \mathrm{odd}}\frac1m+O_{p,t}(1).                        \tag{4}
$$

For a one-sign slice subtract the common limiting constant. Localize with smooth cutoffs equal to one near the zeros and with disjoint, positively separated supports. The remainder tends to zero in $H^1$, and cross terms of different cutoffs in (3) vanish by the $L^1$ bounds. In each cutoff rescale by $u=w y$. After zero extension the rescaled function converges in $H^1(\mathbb R)$ to $F_{\pm,m,t}$, possibly interchanging the signs, by the derivative and exponential bounds. This implies convergence of its line energy by the translation formula, bounding small shifts by the derivative and large shifts by the $L^2$ norm. Line energy is invariant under this scaling. Replacing the circle kernel by the line kernel costs $o(1)$: center the circle at the zero, take support radius below $\pi/4$, and the kernel difference on contributing pairs is bounded. The omitted exterior tail is also bounded by a constant times the squared unscaled $L^2$ norm, which tends to zero. Thus the limit on this slice is the sum of the line energies.

## 3. Uniform estimates through degeneracies

Slice-dependent constants in (4) cannot simply be averaged. At fixed integer direction let $D$ bound the slice degree. For either log, the oscillation is at most $J$, total variation at most $C_D J$ by splitting at the critical points, and the derivative is bounded by $C_E |v|\beta t$ since $(1-r^2)/(1\pm tr)\le2$ for $|r|\le1$. For shifts $h<1/\beta$ bound the integrated squared difference by $h^2\|f'\|_1\|f'\|_\infty$. For larger shifts use $hJ\|f'\|_1$. Thus
$$
 H_{\mathbb T}(f)\le C_{E,v} J^2(1+\log\beta),\quad \beta\ge2 .
$$
This suffices for (1) using $\int_0^1J(t)^2dt/t^2=2\pi^2/3$ (substitute $t=\tanh u$ and expand $1/\sinh^2 u$). The two signs and factor $1/4$ give the coefficient $1/6$.

For (2) we need to remove the logarithm. Here is a uniform cutoff bound. If $p\ge0$ is a trigonometric polynomial of degree at most $D$, $A>0$, and $g$ is Lipschitz on $[0,\infty)$ supported on $[0,2]$, then
$$
 H_{\mathbb T}(g(p/A))^{1/2}\le C_D(\sup |g|+\operatorname{Lip}g).          \tag{5}
$$
Constants $p$ are immediate. Otherwise factor the ordinary polynomial obtained by multiplying by a power of $e^{ix}$. On the circle
$$
 p(x)=b\prod_{i=1}^{q}|e^{ix}-z_i|,\qquad q\le 2D,\quad b>0.
$$
For each root choose a radius $r_i>0$ solving
$$
 b\prod_{j=1}^q(|z_j-z_i|+r_i)=2\cdot3^q A .
$$
If $p(x)\le2A$ and $z_i$ is a closest root, then $|e^{ix}-z_i|\le r_i$ by the triangle inequality applied to each factor. Choose cutoffs $\chi_i$ equal to one within distance $r_i$ of $z_i$, vanishing beyond $2r_i$, with Lipschitz constant at most $2/r_i$ and values in $[0,1]$. Order by decreasing radii. The functions $\chi_i\prod_{j<i}(1-\chi_j)$ sum to one on this sublevel set, each with Lipschitz constant at most $2q/r_i$. On the support of $\chi_i$ one has $|p'|\le C_D A/r_i$ by differentiating the product almost everywhere and bounding each remaining factor by $2(|z_j-z_i|+r_i)$. The corresponding piece of $g(p/A)$ has sup norm at most $M=\sup|g|+\operatorname{Lip}g$, support length $O(\min(1,r_i))$ by circle geometry and Lipschitz constant at most $C_D M/r_i$. Cauchy–Schwarz in Fourier space bounds its energy by its $L^2$ norm times the $L^2$ norm of its derivative, at most $C_D M^2$. The triangle inequality proves (5).

Apply (5) to the log as a function of $y=\beta p$, subtracting its value at infinity. Change sign of $p$ first if necessary. Use a smooth cutoff $\chi$ equal to one on $[0,1]$ and zero on $[2,\infty)$ and the partition
$$
 \chi(y)+\sum_{j\ge1}[\chi(y/2^j)-\chi(y/2^{j-1})]=1 .
$$
For the first term the cutoff norm in (5) is $O(J+t)$. For $a=2^j$, $j\ge1$, the rescaled argument $y/a$ lies in $[1/2,2]$ on the piece. A bound for the cutoff norm is
$$
 C\min\{J+at,\ (1+a)t e^{-a/2}/(1-t)\}.
$$
Indeed differentiate the log in $y$ or use exponential convergence of $\tanh(y/2)$ to one. Sum the first bound up to $a\le 8(1+J/t)$ and the second thereafter using $(1-t)^{-1}\le e^J$. This yields
$$
 H_{\mathbb T}(f)^{1/2}\le C_D t(1+J/t)^2 .
$$
The square divided by $t^2$ is integrable on $(0,1)$. This proves the domination needed for (2), including arbitrarily close roots. Finiteness of each $c_m$ follows already by the single slice $(1-\cos x)^{m/2}$ and positivity by the nonconstant profile.

Finally the absolute difference of directional coefficients at $v,v'$ is at most $\sum_i|v_i-v_i'|B_\beta(e_i)$ by the Fourier formula. After the respective normalizations these coordinate bounds are uniform. Homogeneity, rational approximation and integration over the finite surface measure complete both proofs, without interchanging an irrational line limit with a slice expansion.

For related work see [thermal fermion chains](https://arxiv.org/abs/1301.5646), [thermal area laws](https://arxiv.org/abs/1907.04817), [period sensitivity #2971](https://github.com/OpenRSI-Foundation/physics-commons/issues/2971) and [acoustic bosons #4440](https://github.com/OpenRSI-Foundation/physics-commons/issues/4440). The result does not cover general matrix bands, nonconvex cuts or bosonic soft sets.

Run `python -I -B check.py` for illustrative Fourier tests. The slope and edge limits are proved above independently of those discretizations.
