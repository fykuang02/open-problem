# A quantitative dynamic Lindhard bound on the Fermi curve

Take the nearest-neighbor dispersion $\epsilon(p)=-2(\cos p_1+\cos p_2)$
and normalized torus measure $dp=d^2p/(2\pi)^2$. Use the thermodynamic
one-spin particle-hole bubble of [AMPUTATION.md, equation (2)](AMPUTATION.md),
with $f_T(x)=(1+\exp(x/T))^{-1}$,

$$
 \chi(q,i\Omega)=\int
 \frac{f_T(\epsilon(p)-\mu)-f_T(\epsilon(p+q)-\mu)}
      {\epsilon(p+q)-\epsilon(p)-i\Omega}\,dp.
$$

At zero frequency use the continuous divided difference. We allow
any real $\Omega$ on this imaginary-frequency axis, in particular a
bosonic Matsubara frequency. Let $F=\{k:\epsilon(k)=\mu_F\}$, with
$d\sigma=d\ell/((2\pi)^2|\nabla\epsilon|)$, and put
$G(q)=\chi(q,0)-\chi(q,i\Omega)$.

**Theorem.** If $0<T\le10^{-4}$ and $\mu,\mu_F\in[-0.25,-0.224]$
independently, then

$$
 \boxed{\left(\int_{F\times F}|G(k+k')|^2\,d\sigma(k)\,d\sigma(k')
          \right)^{1/2}\le 6|\Omega|^{1/4}.}
 \tag{1}
$$

The same Hilbert-Schmidt bound holds for $k-k'$ by inversion.
For the four equally weighted choices $\omega,\omega'=\pm\pi T$
in [VERTEX.md](VERTEX.md), exactly two transfers $\Omega=\omega+\omega'$
are static. Thus replacing the averaged bubble by the static bubble
at the same $T,\mu$ costs at most $3(2\pi T)^{1/4}$ in operator norm.
This compares two second-order terms. Higher-order interactions are
outside the estimate. At $q=0$ the entire nonstatic bubble vanishes,
so the averaging over the curve is important.

## 1. Positivity and a static upper bound

The result is immediate at $\Omega=0$. Otherwise write
$d=\epsilon(p+q)-\epsilon(p)$, $E_t=\epsilon(p)+td$ and
$w_T=-f'_T$. Pairing $p$ with $-p-q$ makes the bubble real.
The fundamental theorem of calculus gives

$$
 G(q)=\int dp\int_0^1 dt\,
        w_T(E_t-\mu)\frac{\Omega^2}{d^2+\Omega^2},
 \qquad 0\le G(q)\le \chi(q,0).
 \tag{2}
$$

We first show $\chi(q,0)<6$ uniformly. Recall from
[ARCS.md, §2](ARCS.md) that $\chi(q,0)=\int w_T(E-\mu)X_q(E)dE$,
where $X_q$ has total mass one and is the $u\in[0,1]$ average
of the densities $\nu_{a,b}(E)$ of the interpolating bands. In the
window $|E-\mu|\le0.002$ one has $s=|E|/2\in[0.111,0.126]$.
Use $M,H$ as in that density formula. For each fixed $q,E$ the
continuity argument there supplies $v\in[0,1]$ such that

$$
 H\ge \min(3s^2/4,s^3/8)|u-v|^2\ge |u-v|^2/6000 .
$$

On the band interior $0.222u\le 2su\le M\le4$ and $H\le M$.
Consequently (4)–(5) of ARCS imply, almost everywhere,

$$
 \nu_{a,b}(E)
 \le \frac{\log(8\sqrt{6000})+1/2+\log(1/|u-v|)}
          {\pi^2\sqrt{0.222u}}
 \le \frac{7+\log(1/|u-v|)}{4\sqrt u}.
$$

Outside the band the density is zero. For any $z\ge0$ the part
of $[0,1]$ where $\log(1/|u-v|)>z$ has length at most
$\min(1,2e^{-z})$. Moving it to the left endpoint maximizes its
integral against $u^{-1/2}$. Integrating the superlevel estimates
over $z$ therefore bounds the logarithmic contribution by replacing
$\log(1/|u-v|)$ with $\log(2/u)$. Thus
$X_q(E)\le (14+2\log 2+4)/4<5$. Outside the energy window use the
unit mass of $X_q$ and
$w_T(E-\mu)\le T^{-1}e^{-0.002/T}\le10^4e^{-20}$.
This proves the uniform upper bound.

## 2. Mean error over the whole transfer torus

Write $\nu$ for the one-spin density of states of $\epsilon$,
extended by zero off the band. From ARCS (4)–(5) with $a=b=1$,

$$
 0\le\nu(x)\le\frac{\log(16/|x|)+1/2}{2\pi^2},
 \qquad 0<|x|<4.
$$

Writing $a_*=\log4+1/2<2$, integration gives
$\int_{\mathbb R}\nu(x)^2dx\le 8(a_*^2+2a_*+2)/(4\pi^4)<1/4$.
Also $\nu(x)<1/2$ for $|x|\ge0.099$ almost everywhere.
On the regular levels of interest the coarea formula gives the
more precise mass estimate

$$
 \sigma(F)=\nu(\mu_F)\le\frac{\log(16/0.224)+1/2}{2\pi^2}<1/4.
 \tag{3}
$$

We claim $\int G(q)dq\le12|\Omega|$ for $0<|\Omega|\le 1/256$.
In (2) the region $|d|\ge1/16$ contributes at most
$6\cdot256\Omega^2\le6|\Omega|$ by the static upper bound.
To treat $|d|<1/16$, integrate over $p$ and $q$ together. The momenta
$p,p+q$ are then independent and uniform. Their energies $x,y$ have
joint density $\nu(x)\nu(y)$. At every $t$ the linear change to
$(E_t,d)=((1-t)x+ty,y-x)$ has determinant one.

For $|E_t-\mu|\le1/16$ both energies have absolute value at least
$0.224-2/16=0.099$. The integral in $E_t$ of the two densities
times $w_T(E_t-\mu)$ over this interval is at most $1/4$,
since $w_T$ has unit integral. On its complement,
$w_T(E_t-\mu)\le16/e<6$ by maximizing $T^{-1}e^{-1/(16T)}$.
There we can bound the product integral without the weight by

$$
 \int_{\mathbb R}\nu(x)\nu(x+d)\,dx\le\|\nu\|_2^2<1/4
$$

using $x=E_t-td$. The contribution of the whole small-$d$ region
is at most $(1/4+6/4)\pi|\Omega|<6|\Omega|$, since the integral of
$\Omega^2/(d^2+\Omega^2)$ on the line is $\pi|\Omega|$.
This proves the claim. In particular

$$
 \int G(q)^2\,dq\le6\int G(q)\,dq\le72|\Omega|.
 \tag{4}
$$

## 3. Geometry of the projection

Put $s_F=-\mu_F/2$. The curve $F$ lies strictly inside
$(-\pi,\pi)^2$. It is a smooth centrally symmetric strictly convex
oval. Indeed its two halves are given by
$x=\pm g(y)$ with $g(y)=\arccos(s_F-\cos y)$ on
$|y|\le\arccos(s_F-1)$. In the interior of this interval,

$$
 g''(y)=-\frac{s_F(1-\cos g(y)\cos y)}{\sin^3 g(y)}<0 .
$$

On the full curve $|\nabla\epsilon|^2=4(\sin^2 x+\sin^2 y)
\ge 4s_F(2-s_F)>4/5$, since the maximum of the sum of squared
cosines at fixed sum $s_F$ occurs when one cosine is one.
The positive curvature is
$s_F(1-\cos x\cos y)/(\sin^2 x+\sin^2 y)^{3/2}$ by implicit
differentiation. Hence the tangent angle $\theta$ runs once
around the circle, with

$$
 \frac{d\sigma}{d\theta}
 =\frac{\sin^2 x+\sin^2 y}{8\pi^2s_F(1-\cos x\cos y)}
 \le\frac{1}{4\pi^2s_F}<\frac14 .
 \tag{5}
$$

Here $\sin^2 x+\sin^2 y\le 2(1-\cos x\cos y)$.

The sum map $(k,k')\mapsto q=k+k'$ modulo $2\pi$ has absolute
Jacobian $J=|\sin(\theta-\theta')|$ in arc length coordinates.
For $0<r\le1$ and fixed $\theta$, the set $J<r$ has angular
length $4\arcsin r\le2\pi r$ by convexity of arcsine. By (3)
and (5) its product measure on $F\times F$ is at most $\pi r/8$.

On $J\ge r$ every $q$ has at most eight ordered preimages.
Indeed the planar sum $b$ must belong to $(-2\pi,2\pi)^2$,
so there are at most two lifts per coordinate. If $b=0$ the
tangents are parallel and $J=0$. Otherwise $k,k-b=-k'$ lie on
the oval, so they are the endpoints of a chord of length $|b|$
parallel to $b$. Parameterize the lines in that direction by
their perpendicular displacement. Chord length is strictly concave
in this parameter. For two different lines the strict convexity
of the enclosed body puts every strict convex combination of the
respective left endpoints in the interior, and likewise for the
right endpoints. The intermediate chord is therefore strictly
longer than the same convex combination of the two lengths.
There are at most two lines with length $|b|$, and the oriented
difference $b$ fixes the order of the endpoints on each line.

## 4. Integration of the two regions

Use $G\le6$ on $J<r$. On $J\ge r$ apply the area formula with
the multiplicity just proved and the lower gradient bound.
The normalized $dq$ cancels one of the two factors $(2\pi)^{-2}$
in the surface measures. For $0<|\Omega|\le1/256$, (4) gives

$$
 \begin{aligned}
 \int_{F\times F}G(k+k')^2\,d\sigma\,d\sigma'
 &\le \frac{36\pi r}{8}
       +\frac{8}{(2\pi)^2(4/5)r}\int G(q)^2\,dq \\
 &\le \frac{36\pi r}{8}
       +\frac{8\cdot72|\Omega|}{(2\pi)^2(4/5)r}.
 \end{aligned}
$$

With $r=\sqrt{|\Omega|}$ the right side is less than
$36\sqrt{|\Omega|}$. For $|\Omega|\ge1/256$ the Hilbert-Schmidt
norm is at most $6\sigma(F)<6/4\le6|\Omega|^{1/4}$. This proves (1).

## 5. Numerical checks

Run `python -IBSO check_dynamic.py` in this directory.
The [standalone checker](check_dynamic.py) uses rational arithmetic.
It bounds $\pi$ by Machin's identity and alternating arctangent sums,
using $3.14<\pi<22/7$. For upper logarithm bounds it compares
the argument to the positive exponential partial sum through degree 45
at the proposed upper endpoint. The code verifies the scalar
inequalities. The density representation and the geometric and
integral arguments are analytical.
