# One peak at all switching rates for a weak flashing sawtooth

Partial result for [PC-91246](https://github.com/OpenRSI-Foundation/physics-commons/issues/11147).

**Theorem.** Fix any $0<a<1/2$, $b=1-a$. For sufficiently small $H>0$ depending on $a$, the signed velocity of the equal-rate switching sawtooth in the question has exactly one critical point on $0<f<\infty$. It is a nondegenerate maximum. The velocity is strictly positive and its derivative is strictly positive before the peak and strictly negative after it. The peak rate is $f_0(a)+O_a(H^2)$, with $f_0$ determined below.

The [proposal note of Zhang and Cui](https://github.com/DelicateNorman/flashing-ratchet-resonance/blob/b745916a45cb8220228d1ee2c61c942a67aa082b/proof.md) proves endpoint statements and uniqueness of the global maximum in two deep-well regimes. See also [Mandal, Chakraborty and Chaudhuri](https://doi.org/10.1063/5.0358968) for the resonance and [Saakian and Klümper](https://doi.org/10.1103/PhysRevE.97.012153) for the matching approach. The point here is to exclude every secondary peak and stationary shoulder in the shallow-well regime, including rates escaping to either endpoint. No height threshold uniform in the shape is claimed.

## 1. An odd expansion with rate control

Let $D$ be the spatial derivative on the unit circle, $P$ remove the mean, and $D^{-1}$ be the zero-mean primitive after removing the mean. Set $W=V/H-1/2$ and $h=W'$. The conditional ON and OFF densities $u,v$ each have integral one. The stationary equations in the orientation of the question are
$$
D(u+v)=-2J-Hhu,\qquad D^2 v=f(v-u).
$$
Thus $J=-H\int hu/2$, and eliminating $v$ gives
$$
u=1-H T_f(hu),\qquad T_f=\tfrac12(D^{-1}-D G_f),\quad
G_f=(-D^2+2f)^{-1}.
$$
Indeed the nonzero Fourier multiplier of $T_f$ at wave number $k$ is $(k^2+f)/(ik(k^2+2f))$. The constant mode is zero. The integrated equation encodes the continuous flux matching at the two corners.

Here are bounds justifying the expansion also at arbitrarily large rates. Since $D T_f=P-fG_fP$ and the positive resolvent has convolution mass $1/(2f)$, $T_f$ is bounded from $L^1$ to functions of bounded variation with zero mean, uniformly in $f$. In one dimension this controls the sup norm. Multiplication by $h$ is bounded on the space of functions of bounded variation, with constants depending on $a$. The Neumann series for $u$ therefore converges for sufficiently small $|H|$ uniformly in $f$. For $f\ge1$,
$$
\|\partial_f T_f g\|_1=\|G_f^2 Dg\|_1
\le \frac{\operatorname{Var}(g)}{4 f^2}
$$
by convolution with the derivative measure. In a differentiated product, factors before this derivative act boundedly on bounded variation and factors after it on $L^1$. On bounded intervals including $f=0$, $G_fP$ is analytic locally as an operator from $L^1$ to functions with integrable first derivative. This follows from the periodic mean-zero inverse of $-D^2$ (bounded Green function with bounded first derivative) and the resolvent identity. Equivalently one can differentiate $D T_f=P-fG_fP$ on this subspace. This gives uniform control through two rate derivatives on compact intervals.

Reversing the order of the factors in $\int h(T_f h)^j1$, where $h$ inside the power denotes multiplication, gives the factor $(-1)^j$ by skew-adjointness. The constant term in the integral vanishes too. Consequently
$$
J=H^3 Q(f)+O_a(H^5),\qquad Q(f)=\tfrac12\int h(T_f h)^2
$$
where the square now denotes the squared function. The error holds with two derivatives on compact intervals. Globally the first derivative of the error is $O_a(H^5/(1+f)^2)$ by the preceding bounds and summation of a geometric series with a linear factor.

## 2. Exact leading profile

Put $x=\sqrt{f/2}$, $d=b-a$, $K=1-d^2=4ab$. Since $Dh=(\delta_0-\delta_a)/(ab)$, the Green kernel $\cosh(2x(1/2-y))/(4x\sinh x)$ for $0\le y\le1$ gives
$$
2T_f h=W-G_f Dh,\qquad
R=\frac{\sinh(ax)\sinh(bx)}{2ab\,x\sinh x}.
$$
Parameterize each branch from bottom to top by $t=2W\in[-1,1]$. On the branch of length $\ell$ the right side is $t/2+R\sinh(\ell xt)/\sinh(\ell x)$. The short branch enters with plus sign and the long one with minus sign. Integrating gives
$$
8Q=R[F(ax)-F(bx)]+R^2[B(ax)-B(bx)]
$$
where $F(y)=\coth(y)/y-1/y^2$ and $B(y)=(\coth(y)/y-1/\sinh^2 y)/2$. Equivalently
$$
Q(f)=\frac{N(x)}{64a^2b^2 K\, x^3\sinh^2 x},
$$
$$
N(x)=Kx(2d\sinh^2 x+\sinh x\sinh(dx))
 +(\cosh x-\cosh(dx))(\sinh(dx)-7d\sinh x).
$$
In particular $Q(f)\sim d/(16a^2b^2 f)$ at infinity. Differentiating the explicit formula gives $Q'(f)\sim-d/(16a^2b^2 f^2)$ since hyperbolic ratios with unequal exponents have exponentially small corrections and the next algebraic term is of order $f^{-3/2}$.

## 3. A moment proof of one peak

For even $m\ge2$ write the coefficient of $x^{m+1}$ in $N$ as $2^m B_m/(m+1)!$. Hyperbolic addition gives
$$
B_m=K(m+1)\left(d+\frac{b^m-a^m}{2}\right)
 +(1+7d)b^{m+1}+(7d-1)a^{m+1}-d^{m+1}-7d.
$$
The linear term vanishes, $B_2=B_4=0$ and $B_6=7dK^3/8>0$. For even $m\ge4$ the coefficient ratio of $N$ to $x^3\sinh^2x$ is $8M_m$, with
$$
M_m=\frac{B_m}{(m-1)m(m+1)}=\int_0^1 s^{m-2}P_d(s)\,ds.
$$
The integral works also for $m=2$. With $u=(b-s)_+$, $v=(a-s)_+$, $w=(d-s)_+$ the spline is
$$
P_d(s)=K[d(1-s)+(u-v)/2]
 +[(1+7d)u^2+(7d-1)v^2-w^2-7d(1-s)^2]/2 .
$$
This follows by direct integration of each truncated power.

**Sign lemma.** $Y(y)=\int_0^y(1-s^2)P_d(s)\,ds$ changes sign just once in $(0,1)$, from positive to negative.

First $I(y)=\int_0^y P_d(s)\,ds>0$ for $0<y\le a$. For $y\le\min(a,d)$ the integrand is
$$
P_0(s)=[4d^3s+d^3-2d^2+14ds^2-4ds+d-2s^2]/4 .
$$
For $d\ge11/50$ the quadratic $I(y)/y$ has positive leading coefficient and negative discriminant $d(d-1)^3(3d^2+9d-2)/12$. For smaller $d$, $P_0$ is decreasing up to $d$ (both endpoint derivatives are negative) and $P_0(d)=d(4d-1)(d^2+4d-1)/4>0$. If $d\le y\le a$ then
$$
12I(y)/d=14y^3-12y^2+3y+d^2(6y^2+3y-2).
$$
The first three terms are positive together. If the last factor is negative, substitute $y^2$ for $d^2$ to bound the expression below by $y(6y^3+17y^2-14y+3)>0$. Integration by parts now gives $Y(y)=(1-y^2)I(y)+2\int_0^y sI(s)\,ds>0$ through $a$.

On $[a,1]$ the negative set of $P_d$ is a single interval. Here are the details to handle the possible orders of the knots.

- If $a<d$, the piece $[a,d]$ is $(1-d)^3(3-8s)/8$, decreasing.
- On $[\max(a,d),b]$ the spline is a convex quadratic with coefficient $1/2$ on $s^2$. At $b$ its value is $d(1-d)^2(4d-3)/8$.
- From $b$ to 1 it is $d(1-s)[K-7(1-s)/2]$, positive near 1. When $d\le3/4$ the middle quadratic ends nonpositive, so its negative portion joins the negative portion to the right if present. Any negativity in the first piece continues into the quadratic. When $d>3/4$ the middle piece starts negative at $d$ and ends positive, and the last piece is positive inside.

In all cases there must be negativity since $Y(1)=M_2-M_4=0$ while $Y(a)>0$. As $Y$ increases strictly to zero near 1, the stated sign change follows.

For even $m\ge4$, integration by parts yields
$$
M_{m+2}-M_m=(m-2)\int_0^1 s^{m-3}Y(s)\,ds.
$$
Once such an integral is nonpositive all later ones are strictly negative, by comparing the extra power of $s$ to its value at the sign change. The first difference is positive, and $M_m\to0$ by dominated convergence. Thus the ratios increase and then decrease, with at most one equality at the top.

For clarity, the final series argument also controls multiplicities. For any positive level $c$, subtract $c$ times the denominator from the numerator of $Q$. After dividing out $x^5$ this is an entire series in $x^2$ with negative end signs and at most one finite consecutive block of positive coefficients (zeros ignored). If there is a positive block, divide by the monomial at its first index and differentiate with respect to $x^2$. The resulting Laurent series has positive coefficients followed by negative ones. Dividing it by the monomial of its last positive coefficient makes it strictly decreasing on the positive axis, with any zero simple. Rolle's theorem gives at most two positive intersections counting multiplicity. This argument is related to [unimodality preservation for ratios of series](https://arxiv.org/abs/2408.01755).

The coefficient ratios are positive after their initial zero. Hence $Q>0$, $Q'(0)>0$, and $Q$ vanishes at both ends. Its maximum is attained, unique and of multiplicity exactly two as a level contact. Every positive lower level in its range has two simple crossings. This proves the two strict derivative signs everywhere else. Define $f_0(a)$ as the unique zero of $Q'$.

## 4. Transfer to the exact current

On a small closed neighborhood of $f_0$, $Q''$ is strictly negative. Compact convergence through two derivatives of $J/H^3$ gives one simple critical point there and the claimed displacement bound. On the complement, $(1+f)^2|Q'|$ has a positive lower bound by continuity, the low-rate slope and the explicit high-rate limit. The global derivative control therefore preserves both signs for all sufficiently small $H$. The current vanishes at both endpoints by the stationary equations at zero and infinite switching (or the endpoint results in the proposal), giving strict positivity throughout.

[check.py](check.py) checks moment and spline identities at rational inputs and compares the closed expression with the branch formula and Simpson integration. [Output](check_output.txt) is a consistency check. The proof does not depend on sampling. No argument here precludes secondary critical points at larger heights.

## Reproduction

Run `python -B -I -X utf8 check.py` from this directory with Python 3.14 and assertions enabled. Only the standard library is required. Compare with the [saved output](check_output.txt). See the [work log](log.md) for the checks and their scope.
