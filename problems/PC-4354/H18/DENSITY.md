# Free Fermi level at density 7/8

The dispersion is $\epsilon(k)=-2(\cos k_1+\cos k_2)$ in hopping units.
Use normalized Lebesgue measure $d^2 k/(2\pi)^2$ on the momentum torus.
At zero temperature the free density counts both spins,

$$
 n_{\rm free}(\mu)=2\int {\bf1}_{\epsilon(k)<\mu}\frac{d^2 k}{(2\pi)^2}.
$$

For the unique $\mu_{\rm free}$ at density $7/8$,

$$
 \boxed{0.118279790396268330275
 < -\mu_{\rm free}/2 < 0.118279790396268330276.}
 \tag{1}
$$

All displayed decimal endpoints are exact rationals. This is a bare-band
calculation and makes no assertion about the interacting chemical potential.

## 1. Reduction to one elliptic integral

Define

$$
 F(z)=\int_0^{\pi/2}
 \frac{d\theta}{\sqrt{\cos^2\theta+z\sin^2\theta}},
 \qquad 0<z<1 .
$$

Each cosine has density $1/(\pi\sqrt{1-x^2})$ on $(-1,1)$.
For $0<v<2$, convolution and the energy scale give the one-spin density
of states

$$
 \nu(-2v)=\frac{1}{2\pi^2}\int_{v-1}^1
 \frac{dx}{\sqrt{(x+1)(x-v+1)(1-x)(1+v-x)}}
 =\frac{F(v^2/4)}{2\pi^2}.
$$

The last identity uses
$\sin^2\theta=2(x-v+1)/((2-v)(x+1))$. By symmetry
$n_{\rm free}(0)=1$. Thus

$$
 D(s):=1-n_{\rm free}(-2s)=\frac{2}{\pi^2}\int_0^s F(v^2/4)\,dv .
 \tag{2}
$$

This is continuous and strictly increasing for $0<s<2$.

## 2. Expansion at zero and the additive constant

Put
$$
 a_j=\left(\frac{\binom{2j}{j}}{4^j}\right)^2,\qquad
 d_j=2\sum_{h=j+1}^{2j}\frac1h,\qquad
 L(z)=\log(4/\sqrt z).
$$
We use the exact expansion
$$
 F(z)=\sum_{j=0}^\infty a_j z^j (L(z)-d_j).
 \tag{3}
$$

For a derivation, let $A(z)=\sum a_j z^j$ and $G(z)=\sum a_jd_j z^j$.
Since $0<a_j\le1$ and $0\le d_j<2$, both series converge for $|z|<1$.
Expanding $(1-(1-z)\sin^2\theta)^{-1/2}$ by the binomial series
and integrating the even powers of sine yields
$F(z)=(\pi/2)A(1-z)$. Here the integral of $\sin^{2j}\theta$ on
$[0,\pi/2]$ is $(\pi/2)\binom{2j}{j}4^{-j}$ by integration by parts.
The coefficient ratio $a_{j+1}/a_j=(j+1/2)^2/(j+1)^2$ gives
$\mathcal D A=0$ where

$$
 \mathcal D y=z(1-z)y''+(1-2z)y'-y/4 .
$$

This equation is invariant under $z\mapsto1-z$, so $\mathcal D F=0$.
By differentiation $\mathcal D(AL)=(z-1)A'+A/2$.
Its coefficient at degree $j$ is
$(2j+1)a_j/(4(j+1))$. This also equals
$(j+1)^2a_{j+1}(d_{j+1}-d_j)$, the coefficient in $\mathcal D G$,
since $d_{j+1}-d_j=1/((j+1)(2j+1))$. Hence $AL-G$ is a second
solution. It diverges as $L+o(1)$ at zero whereas $A$ tends to one,
so these solutions span the solution space on $(0,1)$.

To check the constant in $L$, put $b=\sqrt z$ and use $x=\tan\theta$.
The substitution $x\mapsto1/(bx)$ on the upper half of the integral gives
$$
 F(z)=2\int_0^{1/\sqrt b}
 \frac{dx}{\sqrt{(1+x^2)(1+b^2x^2)}} .
$$
Dropping the second factor in the denominator increases the result by
at most $b^2\int_0^{1/\sqrt b} x^2/\sqrt{1+x^2}\,dx\le b/2$.
The resulting $2\operatorname{arsinh}(1/\sqrt b)$ lies between
$\log(4/b)$ and $\log(4/b)+b/2$ by
$\sqrt{1+b}\le1+b/2$ and $\log(1+y)\le y$.
This proves $F=L+o(1)$ at zero, fixing both coefficients of the
solution and proving (3).

## 3. Exact rational bounds

For $s$ at either endpoint of (1), set $z=(s/2)^2$ and
$L_s=\log(8/s)>2$. All summands of (3) are positive on the integration
interval. Termwise integration in (2) gives

$$
 D(s)=\frac{2s}{\pi^2}\sum_{j=0}^\infty
 \frac{a_j z^j}{2j+1}\left(L_s+\frac1{2j+1}-d_j\right).
$$

The sum from $j=12$ on, before the prefactor $2s/\pi^2$, lies in
$[0,(L_s+1)z^{12}/(1-z)]$.

Run `python -IBSO check_density.py` using the Python standard library.
The [checker](check_density.py) uses exact fractions. For
$L_s=6\log 2+\log(1/(8s))$ it bounds each $\log x$ by summing
$2\sum_{j=0}^{35}t^{2j+1}/(2j+1)$, $t=(x-1)/(x+1)$, with an upward
allowance $2t^{73}/(73(1-t^2))$. Both arguments have $0<t<1$.
The checker encloses $\pi$ by Machin's identity and alternating arctangent
bounds. For the identity, doubling $\arctan(1/5)$ twice keeps the
angle in $(0,\pi/2)$, and subtracting $\arctan(1/239)$ gives a
positive angle of tangent one in the same quadrant.

Outward rounding gives the following intervals for the two evaluations.

| $s$ | $10^{25}(D(s)-1/8)$ |
|---|---:|
| 0.118279790396268330275 | $[-3302,-3301]$ |
| 0.118279790396268330276 | $[5243,5244]$ |

The opposite signs and strict monotonicity yield (1).
