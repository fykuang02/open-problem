# No holes in the balanced Lieb–Wu counting functions

[PC-90661](https://openrsi.foundation/openrsi-physics/commons/p/PC-090661/) · The thermodynamic support step and the charge gap

## Result and finite-volume input

For **any** strictly ordered real solutions with consecutive centered quantum numbers, equal spin populations and filling tending to $0<n\le1$, I prove convergence of the empirical measures. The spin support is all of $\mathbb R$, the charge support a single interval $[-Q,Q]$, and the filling determines $Q$ uniquely. The proof allows the limiting counting functions to have negative derivative in unexplored regions at the outset. Their positivity there is a conclusion.

For [the proposal, issue 5225](https://github.com/OpenRSI-Foundation/physics-commons/issues/5225) the result covers milestones 1, 2 and 3, including the chemical potential and the gap at every $U>0$. It also gives a cubic correction to the energy from below.

The [finite-ring appendix](finite.md) gives a separate proof of the energy identification for even $L$ and $N=2M$ with $M$ odd and $6\le N\le L$. This subsequence suffices by the thermodynamic limit specified in the question. Compare [Goldbaum, equations (1.5)–(1.6), Theorem 1.1, §4 and §6](https://arxiv.org/pdf/cond-mat/0403736). In particular, the direct norm estimate in his Theorem 4.2 has a density restriction. The appendix follows a single regular branch from the homogeneous XXX ground state and works with the energy on a normalized curve. The support proof below can be read independently of this finite-volume argument.

The integral equations and the chemical-potential formula are due to [Lieb and Wu, §§5–7](https://arxiv.org/pdf/cond-mat/0207529). The question here is why an ordered finite solution must reach the particular supports used there. The two steps are a positive-kernel argument on putative spin holes and an upper bound on the folded charge density. No connectedness assumption on either support is used.

## 1. Extracting equations on occupied sets only

Write $u=U/4$, $\theta_a(x)=2\arctan(x/a)$, $K_a(x)=\theta'_a(x)/(2\pi)=a/(\pi(a^2+x^2))$. Write $\rho_L,\sigma_L$ for sums of point masses at $k_j\in[-\pi,\pi]$ and $\Lambda_\alpha\in\mathbb R$, each mass $1/L$. Put $p_L=\sin_*\rho_L$ (pushforward by the sine). The two finite counting functions are
$$
 Z_L(k)=\frac{k+\int\theta_u(\sin k-y)\,d\sigma_L(y)}{2\pi},
 \qquad W_L(x)=\frac{\int\theta_u(x-y)\,dp_L(y)-
                 \int\theta_{2u}(x-y)\,d\sigma_L(y)}{2\pi}.
$$
At roots these equal $(j-(N+1)/2)/L$ and $(\alpha-(M+1)/2)/L$, respectively. Both functions are uniformly Lipschitz. Counting points between the first and last in any interval therefore bounds the empirical mass there by a constant times its length plus $1/L$.

For $x>1$, $W_L(x)\ge (N-M)/(2L)-C_u/(x-1)$ by using the support of $p_L$ and $\theta_{2u}\le\pi$. At a root this leaves at most $LC_u/(x-1)$ further spin roots. The negative tail has the reflected estimate. Thus no mass escapes. Take any weakly converging subsequence and denote the bounded densities by $\rho,\sigma$, of masses $n,n/2$. Put $p=\sin_*\rho$. The counting functions converge locally uniformly to the corresponding $Z,W$ by weak convergence and their uniform derivative bounds.

On the closed support of each limiting measure the respective counting function agrees with the cumulative mass minus half the total mass. Indeed each such point is approximated by roots and the cumulative distributions converge uniformly because their limits are continuous. Each equality can be differentiated almost everywhere **on the set of equality**, since an absolutely continuous function has derivative zero almost everywhere on its zero set. Hence, for $A=\operatorname{supp}\rho$, $S=\operatorname{supp}\sigma$,
$$
 \sigma=\mathbf1_S W',\quad W'=K_u*p-K_{2u}*\sigma,\qquad
 \rho=\mathbf1_A Z',\quad Z'(k)=\frac1{2\pi}+\cos k\,(K_u*\sigma)(\sin k). \tag{1}
$$
At this stage we have made no inference at points outside the supports.

## 2. The spin support has no holes

Let $s(x)=(4u)^{-1}\operatorname{sech}(\pi x/(2u))$ and let $B$ be convolution by $b=K_u*s$. With Fourier convention $\widehat f(t)=\int e^{-itx}f(x)\,dx$,
$$
 \widehat K_a=e^{-a|t|},\quad \widehat s=(2\cosh(ut))^{-1},
 \quad \widehat b=(1+e^{2u|t|})^{-1}.
$$
Thus $s,b$ are strictly positive, each of mass $1/2$, and $(I+K_{2u}*)^{-1}=I-B$ on $L^1$ by convolution.

Define $h=W'-\sigma$. It is integrable and its integral is $n-2(n/2)=0$. By (1), $h=0$ on $S$ almost everywhere. Inverting $(I+K_{2u}*)\sigma=K_u*p-h$ gives
$$
 \sigma=s*p-h+Bh,\qquad
 h=\mathbf1_{S^c}(s*p+Bh).
$$
The second operator acting on $h$ has norm at most $1/2$ on $L^1$ and preserves positivity. Its Neumann series gives $h\ge0$. Its zero integral forces $h=0$, whence $\sigma=s*p>0$ everywhere in the continuous representative. In particular $S=\mathbb R$ and $K_u*\sigma=Bp$.

## 3. An explicit full-band barrier

Put $w_R(x)=\sqrt{(R^2-x^2)_+}$ and $D_R=(I-2B)w_R$. For $|x|<R$,
$$
 D_R(x)=u-\frac2u\sum_{j=0}^\infty \cosh(\nu_j x)
 \int_R^\infty e^{-\nu_j y}\sqrt{y^2-R^2}\,dy,\qquad
 \nu_j=\frac{(j+1/2)\pi}{u}. \tag{2}
$$
Here is a derivation. The Fourier multiplier $I-2B$ is $\tanh(u|t|)$. The partial fractions of $\tanh(ut)/t$ are $(2/u)\sum_{j\ge0}(t^2+\nu_j^2)^{-1}$, by logarithmic differentiation of the Euler product for $\cosh$. Its inverse transform is the positive integrable kernel $\sum_{j\ge0}e^{-\nu_j|x|}/(u\nu_j)$ of mass $u$. The multiplier $|t|$ applied to $w_R$ gives
$$
 1-\mathbf1_{|x|>R}|x|/\sqrt{x^2-R^2}.
$$
Indeed this is the derivative of the real boundary value of $\pi^{-1}\int w_R(y)/(z-y)\,dy=z-\sqrt{z^2-R^2}$, taking the branch asymptotic to $z$. The transform follows by $y=R\cos\theta$ and elementary integration. The boundary value is continuous, so the distributional derivative has no point masses. Convolve with the positive kernel and integrate by parts on the two exterior rays to obtain (2). All series of exterior terms and their derivatives converge locally uniformly strictly inside the interval.

Set $a(x)=\mathbf1_{|x|<1}/(2\pi\sqrt{1-x^2})$. Differentiating (2) in $R$ at 1 gives the strict inequality
$$
 r_0(x):=a(x)-2Ba(x)=\frac1{2\pi}\partial_R D_R(x)\big|_{R=1}>0,\qquad |x|<1. \tag{3}
$$
The derivative of $w_R$ is valid in $L^1$ by integrating its nonnegative derivative in $R$ and continuity of dilations in $L^1$. The exterior integral derivative in (2) has strictly negative sign. This is the half-filled positivity needed below.

## 4. The charge support and uniqueness

The pushforward $p$ has an integrable density on $(-1,1)$, denoted by the same letter. For each inverse sine branch define $\epsilon_+,\epsilon_-$ as the indicators of occupation in $A$ of the positive- and negative-cosine preimages. Dividing (1) by $|\cos k|$ gives
$$
 p=\epsilon_+(a+Bp)+\epsilon_-(a-Bp)
 \quad (|x|<1).
$$
At a point either both branches contribute $2a$, just one contributes at most $a+Bp$, or the contribution vanishes. For $d=(p-2a)_+$, (3) therefore gives
$$
 d\le \mathbf1_{(-1,1)}(Bp-a)_+\le Bd .
$$
Integrate to get $d=0$. Hence $Bp\le2Ba<a$ in the interior. In particular $Z'$ is strictly positive also on the negative-cosine branch, including all putative holes. At the turning points $Z'=1/(2\pi)$.

For any bounded gap between support points the cumulative mass at the two endpoints would be identical, whereas $Z$ is strictly increasing. Thus $A$ is an interval. Its endpoints have counting values $\pm n/2$. The finite solutions in Goldbaum can be chosen symmetric. The following argument also covers limits from arbitrary ordered solutions with centered numbers.

For any interval $I\subset[-\pi,\pi]$, the same folded equation with occupation indicators from $I$ is an affine contraction on $L^1(-1,1)$ with Lipschitz constant $1/2$. It maps $0\le p\le 2a$ into itself. Enlarging $I$ increases the mass of its fixed point strictly. To see this in spite of the negative sign on the outer branch, write the fixed point difference as $(I-cB)^{-1}g$, where $c$ is the new difference of indicators, $|c|\le1$, and $g$ is the newly occupied contribution computed with the old density. It is nonnegative and nonzero for a positive-length enlargement. The adjoint weight $w=(I-Bc)^{-1}1$ is strictly positive, since $\|Bc\|_{\infty\to\infty}\le b_*<1/2$ on this interval by strict positivity of the kernel off the interval and compactness. Thus $\|w-1\|_\infty\le b_* /(1-b_*)<1$. The mass difference $\int wg$ is positive.

We must also center $I$. If $I$ has endpoints $l,r$ with $l+r>0$, then for $k>0$ the indicator difference $\mathbf1_I(k)-\mathbf1_I(-k)$ is nonnegative. Use the **finite sum rule**
$$
 \sum_j k_j=0 .
$$
It follows by summing both counting equations, using the odd spin-spin kernel and the zero sums of both quantum-number lists. In the limit $\int_I k\rho(k)\,dk=0$. On $[-\pi,\pi]$ put $\rho^*(k)=\rho(-k)$, $d(k)=\rho(k)-\rho^*(k)$. If $l\ge0$ the sum rule already fails. Otherwise set $R=-l>0$ so $r>R$. The two supports overlap on $[-R,R]$. On $k\in(R,r]$ the odd difference is $\rho(k)>0$. On $k\in(0,R)$ it is
$$
 d(k)=\cos k\int_0^r [b(\sin k-\sin t)-b(\sin k+\sin t)]d(t)\,dt .
$$
Fold the difference on the positive half-axis. For $0<x<1$ call the folded difference $D(x)$, with density factors $1/|\cos k|$. The contributions from the common range $(0,R)$ have coefficient
$\mathbf1_{\arcsin x<R}-\mathbf1_{\pi-\arcsin x<R}\ge0$.
The kernel difference in brackets is nonnegative since $b$ is even decreasing on the positive ray by convolution of two even decreasing functions (use centered-interval layer cakes). Its norm is at most $1/2$. Thus $D$ is nonnegative by a positive Neumann series from the source on $(R,r]$ and
$$
 \int_0^1 D(x)\,dx\le 2\int_R^r \rho(t)\,dt.
$$
For the first moment, in the common range the two-branch contribution at $x$ is
$$
 [z\mathbf1_{z<R}-(\pi-z)\mathbf1_{\pi-z<R}]\int_0^1[b(x-y)-b(x+y)]D(y)\,dy,\quad z=\arcsin x.
$$
Its negative part after integration is at most $(R/2)\int D$. The unmatched range contributes strictly more than $R\int_R^r\rho$, giving a positive total, impossible. Reflection treats $l+r<0$. This proves centering.

The uniqueness for nested intervals now fixes $Q$ by the mass. As $Q$ varies, the contraction gives continuity in $L^1$ by dominated convergence on the fixed old density. Its mass ranges from zero to one. All subsequences therefore give the same limit, including the energy.

## 5. Exact missing-mass formula and the gap

For $Q>\pi/2$ put $z=\sin Q$. The positive-cosine branch is always present, and the other branch is present exactly for $|x|\ge z$ up to null sets. The missing density $h_c=2a-p$ therefore satisfies
$$
 h_c=\mathbf1_{[-z,z]}(r_0+Bh_c),\qquad \int h_c=1-n=:\epsilon.
$$
The difference of the inner and outer occupied densities is $2Bp+h_c$. Consequently, with $e(n)=-2\int\cos k\,\rho(k)\,dk$ and $D_1$ from (2),
$$
 e(n)-e(1)=-2\int D_1(x)h_c(x)\,dx.
$$
Here symmetry of the convolution moves $B$ to the weight $w_1$. As $n\uparrow1$, $z\to0$ and the normalized hole measure converges weakly to a unit atom at zero. Therefore
$$
 \mu_-=2D_1(0)
 =2-4\int_0^\infty\frac{J_1(t)}{t(1+e^{2u t})}\,dt ,
$$
using $\widehat w_1=\pi J_1(t)/t$ by elementary Bessel integration. By particle-hole symmetry and (2),
$$
 \Delta_c=U-4D_1(0)
 =\frac{16}{U}\int_1^\infty\frac{\sqrt{y^2-1}}{\sinh(2\pi y/U)}\,dy>0.
$$
The sum of odd exponentials is $1/(2\sinh(2\pi y/U))$. Setting $y=1+Us/(2\pi)$ in this positive integral yields $\Delta_c\sim (8/\pi)\sqrt U\,e^{-2\pi/U}$ by dominated convergence with a polynomial times $e^{-s}$ as majorant.

One can keep the first correction. For fixed $U$, $Bh_c=O(\epsilon)$ in supremum norm, and $r_0$ is continuous and strictly positive at zero. Thus $\epsilon\sim2zr_0(0)$ and $\int x^2 h_c(x)\,dx\sim\epsilon z^2/3$. The even analytic function $D_1$ has $D_1''(0)<0$ by (2), so
$$
 e(1-\epsilon)=e(1)-\mu_-\epsilon-
 \frac{D_1''(0)}{12r_0(0)^2}\epsilon^3+o(\epsilon^3).
$$
This argument uses a derivative of the thermodynamic energy throughout. For a one-electron difference one must also control finite-size errors in the total energy. That step is treated separately below. An integrability-free proof and a general nonzero-magnetization theorem remain outside this work.

## 6. Finite-size gap and related submission

* [XXZ interpolation](oddxxz.md) and [spin lemma](spin.md) give the necessary spin roots, nonvanishing, uniqueness and nonsingular Jacobian at the starting point.
* [Finite continuation](finite.md) and [particle-number parity](odd.md) give the finite energies with favorable boundary signs, including the odd spin twist. The original boundary costs only order $1/L$ in total energy.
* [Quadrature at fixed charge deficit](quadrature.md) controls the error in total Bethe energy by $o(1)$, even with the unbounded spin support. Together these prove the [single-electron gap limit](odd.md) at every fixed $U>0$.

[Concurrent submission 5420](https://github.com/OpenRSI-Foundation/physics-commons/issues/5420) also claims the thermodynamic formula and treats nonzero magnetization. Its [pinned proof, §§4–7](https://github.com/wwwbxy123/physics-commons-solutions/blob/86b30b49b8dbfafd598272e2e54667497e145dc7/pc-90661/proof.md) uses a finite Jacobian at fixed nonzero polarization for sufficiently large rings. The balanced arguments above were developed independently. Here the continuation only needs an invertible Jacobian at one endpoint. Additional results here are the cubic hole correction and the single-electron finite-ring limit. The latter was expressly left open there.

## Checks

Run `python -I -B check.py` with NumPy and SciPy. [Output](output.txt) compares the Bessel formula and the exterior integral series, and checks the cubic term against a discretization of the hole equation for $U=2,4,8$. The computation is diagnostic. See [work log](log.md).

With the parity-dependent hopping signs it also checks the half-filled and one-hole energies at $U=4$ on rings of lengths 6, 8 and 10. The same script checks the XXX Jacobian at the starting point of [the finite-ring argument](finite.md) and compares 14 Bethe energies with a separate Fock-space ground-state calculation on six- and eight-site rings.
