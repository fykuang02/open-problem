# PC-7261 · An anisotropic kinetic upper bound and a sharp limitation of applying March–Young in each channel

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007261/) · Partial result in dimensions 2 and 3

Write $x=(s,y)\in\mathbb R\times\mathbb R^{d-1}$, $m=d-1$, $K=|B_1^d|/(2\pi)^d$, $a_d=d/(d+2)$ and $W=\int|\nabla\sqrt\rho|^2$. Suppose the density in the question has a one-dimensional upper envelope

$$
\rho(s,y)\le q K R(s)^d,\qquad R>0,\qquad R\in C^1(\mathbb R).
$$

Set $P=\int\rho R^2$ and $G=\int\rho |R'/R|^2$, both assumed finite. Then

$$
T(\rho)\ \le\ a_d P+ W+C_d\left(G+G^{5/6}P^{1/6}\right).
\tag{1}
$$

Equivalently the cost of a relative inflation $\varepsilon\in(0,1)$ of $a_d P$ is at most $W+C_d\varepsilon^{-1/5}G$. Relative to the requested Thomas–Fermi expression the extra envelope cost is exactly

$$
a_d\int \rho\left[R^2-(\rho/(qK))^{2/d}\right].
$$

This is useful for wide slabs, including finite-mass examples with substantial longitudinal variation. On an explicit family below the $5/6$ power of $G$ is optimal **for the method of using the March–Young trial in each transverse momentum channel**, even allowing arbitrary channel densities. This limitation is not a lower bound on $T(\rho)$.

[Lewin, Lieb and Seiringer, §3.2, Theorem 3](https://arxiv.org/pdf/1903.04046#page=10) give a general bound with gradient cost of order $\varepsilon^{-1}$ and discuss the exact one-dimensional inequality. [Gontier, Lahbabi and Maichine](https://arxiv.org/abs/2102.12987) study dimensional reduction for translation-invariant materials. [Csirik](https://arxiv.org/abs/2612.07447) treats a gradient expansion for periodic perturbations. Here the trial density is exact on Euclidean space, and the new estimates concern a smoothed edge of the transverse Fermi disk and the obstruction at moving channel endpoints.

## 1. An exact density construction

Let $h\ge0$ be a compactly supported Lipschitz function of $v\in\mathbb R^m$, normalized by

$$
\int h^2=M=|B_1^d|/2.
$$

For each transverse momentum $p$ use the longitudinal density per spin and its primitive

$$
n_p(s)=\frac{R(s)}{\pi} h(p/R(s))^2,\qquad
A_p(s)=\int_0^s n_p(t)\,dt.
$$

Use an integral of rank-one kernels for each spin. The underlying functions and measures are

$$
\sqrt{\frac{\rho(s,y)}{qK R(s)^d}}\,\sqrt{n_p(s)}
\,e^{i p\cdot y+i u A_p(s)},\qquad
\frac{dp}{(2\pi)^m}\frac{du}{2\pi},\quad -\pi\le u\le\pi.
\tag{2}
$$

The diagonal summed over spins equals $\rho$ since $\int n_p\,dp/(2\pi)^m=KR^d$. Positivity and integrability of the diagonal give a trace-class operator. The Pauli bound follows before multiplication by the common prefactor, which is at most one. Indeed, Fourier transform in $y$ first. For fixed $p$ substitute $z=A_p(s)$ in the longitudinal analysis map on a function $f$. The integral against $\sqrt{n_p}e^{-iu A_p}$ is the Fourier transform of $f(s(z))/\sqrt{n_p(s(z))}$ extended by zero off the range. Flat portions and the image of $\{n_p=0\}$ contribute zero by absolute continuity and the change of variables for monotone maps. The transformed function has squared norm $\int_{\{n_p>0\}}|f|^2$. Plancherel, with the frequency integration restricted to $[-\pi,\pi]$, gives a contraction. This proves the bound even when the primitive has finite range.

Define

$$
J(h)=\int\left(|v|^2 h^2+h^6/3\right)dv,\qquad
D(h)=\int\left|(m/2)h+v\cdot\nabla h\right|^2dv .
$$

The kinetic energy of (2) is exactly

$$
W+\frac{P}{M}J(h)+\frac{G}{M}D(h).
\tag{3}
$$

Indeed the phase derivative contributes $|p|^2+\pi^2 n_p^2/3$ after averaging $u$. The real amplitude is a constant times $\sqrt\rho\,R^{-m/2}h(p/R)$. Its cross term vanishes since the squared norm of the last two factors integrated in $p$ is constant. The derivative in $s$ of those factors produces $D(h)$. These are weak derivatives by the local product rule and dilation in $L^2(dp)$, and (3) gives their global integrability. Equivalently one may first use smooth profiles and approximate in $H^1$ on a fixed bounded support, with a uniform sup norm bound.

## 2. Smoothing only the edge

Put $t=1-|v|^2$, $h_*=(t_+)^{1/4}$. Integration over the slices of the unit $d$-ball shows $\int h_*^2=M$ and $J(h_*)=a_d M$. Indeed the longitudinal momentum interval at $v$ has half-width $\sqrt{t_+}$ and mean squared longitudinal momentum $t_+/3$. The exact minimizer of $J$ has $D(h_*)=\infty$. To repair this, for $0<\delta\le1/2$ replace $h_*$ on $0<t<\delta$ by $t\delta^{-3/4}$ and normalize by a common positive factor to obtain $h_\delta$.

The missing mass before normalization is $O_d(\delta^{3/2})$ since the volume element at the edge is bounded in $dt$. The restoring factor is $1+O_d(\delta^{3/2})$. For any normalized profile supported in the unit ball the mass constraint cancels the first variation, leaving

$$
J(h)-J(h_*)=\frac13\int_{|v|<1}(h^2-h_*^2)^2(h^2+2h_*^2)\,dv.
$$

For $h_\delta$ the integrand is $O_d(\delta^{3/2})$ on the modified strip and $O_d(\delta^3)$ elsewhere. Moreover the squared derivative costs $O_d(\delta^{-3/2})$ per unit volume in the strip and $O_d(t^{-3/2})$ for $\delta<t<1/2$, with bounded cost further inside. Thus

$$
J(h_\delta)-J(h_*)\le C_d\delta^{5/2},
\qquad D(h_\delta)\le C_d\delta^{-1/2}.
$$

Taking $\delta=\min(1/2,(G/P)^{1/3})$ proves (1), with the limit $\delta\downarrow0$ for $G=0$ and the zero density immediate. Choosing instead a sufficiently small dimensional constant times $\varepsilon^{2/5}$ proves the inflation formulation.

## 3. A matching limitation for all choices of channel populations

For the next argument use one spin. Consider channel densities $n_p(s)\ge0$ with $\int n_p(s)\,dp/(2\pi)^m=K R(s)^d$. In the unattenuated channels use exactly the phase prescription in (2), now with these arbitrary densities. Their energy per unit transverse volume integrated over an interval $I$ is

$$
\int_I\int\left(|p|^2 n_p+\frac{\pi^2}3 n_p^3+|\partial_s\sqrt{n_p}|^2\right)\frac{dp}{(2\pi)^m}ds.
\tag{4}
$$

Assume finite energy, so the indicated weak derivatives exist. Subtract $\int_I a_d K R^{d+2}ds$. The resulting excess is nonnegative on every interval. To see this, subtract $R^2 n_p$ in the algebraic terms, which cancels in the difference by the constraint. Their pointwise minimum is at $n_*=\pi^{-1}(R^2-|p|^2)_+^{1/2}$. On the occupied side the excess integrand, including the derivative term, is

$$
\frac{\pi^2}3(n_p-n_*)^2(n_p+2n_*)+|\partial_s\sqrt{n_p}|^2 .
\tag{5}
$$

Take $R(s)=1+s/L$ on $I=[0,L]$, $L$ large. I claim that the excess there is at least $c_d L^{-2/3}$. Put $\delta=L^{-2/3}$ and fix $5/4\le |p|\le 7/4$. Restrict to the interval on which $z=(R^2-|p|^2)/\delta$ runs from 1 to 2. It lies in $I$ and $ds/dz$ is comparable to $L\delta$. Write $\sqrt{n_p}=\delta^{1/4}b(z)/\sqrt\pi$. From (5), using $b\ge0$ and $1\le z\le2$, the integral over this interval costs at least

$$
c L\delta^{5/2}\int_1^2 |b-z^{1/4}|^2 dz
+\frac{c}{L\sqrt\delta}\int_1^2 |b'|^2dz .
$$

Both coefficients are constant multiples of $L^{-2/3}$. The sum of the two integrals has a uniform positive lower bound by Poincaré's inequality and the strictly positive distance of $z^{1/4}$ from constants. Integration over the fixed momentum annulus proves the claim. It uses no dilation ansatz for $n_p$.

## 4. Finite-mass examples in the stated dimensions

Extend $1+t$ on $[0,1]$ to a fixed positive $C^1$ function $R_0(t)$ with exponential tails and bounded logarithmic derivative. Use $R(s)=R_0(s/L)$ and $\rho(s,y)=K R(s)^d b_B(y)$, where $0\le b_B\le1$ equals one on $[-B,B]^m$, vanishes outside the cube of radius $B+1$ in the maximum norm and has uniformly Lipschitz square root. A product of one-dimensional cutoffs suffices. Divide energies by $(2B)^m$ and take $B=L^2$.

In these units $P$ is of order $L$, $G$ is of order $L^{-1}$, and $W=O(L^{-1}+L/B)$. The envelope cost is $O(L/B)$ since it vanishes off the transverse transition region. Equation (1) therefore gives the true Thomas–Fermi term plus $O(L^{-2/3})$. Optimizing the general inflation estimate quoted above would give an order-one error here.

Conversely, for arbitrary longitudinal channel densities as in §3, multiply their trial functions by $\sqrt{b_B}$. At each transverse point their longitudinal and phase energy is (4) times $b_B$, with a nonnegative extra transverse amplitude cost. The Thomas–Fermi term scales as $b_B^{1+2/d}\le b_B$. The central cube therefore retains the full lower bound of §3, and there is no cancellation outside it. This proves the matching order for this channel construction on finite-mass densities. The desired $O(L^{-1})$ remainder on these examples would require a further idea. The unrestricted inequality remains open.

[Check](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` for quadrature of the edge costs and checks of the turning-region estimate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, mpmath 1.3.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
