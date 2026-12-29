# Uniqueness and exact d-wave symmetry of the effective minimizer

We use the full-band functional (2) in [BCS.md](BCS.md) at fixed
**mean** density $7/8$. All minimizations here are in the unrestricted
inversion-even class. In particular there is no imposed symmetry under
exchange of the coordinates. The bubble parameter
$\nu=\nu(U,T)\in[-0.25,-0.224]$ is held fixed during minimization,
with $\nu(U,T)\to\mu_*$ as $U,T\to0$, where $\mu_*=\mu_f(0)$.
The interaction operator is $V=V_{\nu,T}$ throughout. This result
concerns the specified effective functional only.

## Theorem

Write $\kappa$ for the positive coefficient in [SPECTRUM.md](SPECTRUM.md)
and put $\rho=0.003040$. Fix any $0<c_2<1/\rho$. For all sufficiently
small $U>0$ and
$$
 e^{-c_2/U^2}\le T\le 10^{-4},
$$
the minimizer is unique up to a constant phase multiplying $\alpha$.
Its $\gamma$ is square-invariant. If $\alpha\ne0$, it has exactly
$B_{1g}$ symmetry and can be chosen real by one constant phase.
In particular for $1/\kappa<c_1<c_2<1/\rho$ every minimizer has
$\alpha\ne0$ throughout
$$
 c_1\le U^2\log(1/T)\le c_2.
$$
The explicit choice $c_1=132$, $c_2=328$ works, since
$$
 132\cdot7577=1000164>10^6,\qquad 328\cdot3040=997120<10^6 .
$$
The smallness threshold for $U$ is implicit. The theorem strengthens
the positive-temperature statement of [ASYMPTOTIC.md, §7](ASYMPTOTIC.md).
It does not address uniqueness at zero temperature.

## 1. The even subspace orthogonal to a single harmonic

Set $f(k)=\cos k_y-\cos k_x$. With the one-spin measure $d\sigma$
on the free curve $F$ and the kernel $K_*$ of [ASYMPTOTIC.md](ASYMPTOTIC.md),
we have
$$
 \langle v,K_*v\rangle\ge -\rho\|v\|_2^2
 \quad\text{if}\quad v(-k)=v(k),\qquad
 \int_F f v\,d\sigma=0 .
 \tag{1}
$$
Indeed $f$ lies in $B_{1g}$. Under the unitary octant restriction in
[SPECTRUM.md, §1](SPECTRUM.md), orthogonality to $f$ removes exactly
the negative rank-one template from the $B_{1g}$ form. In the other
even sectors all templates are positive semidefinite or zero. The
residual bounds on $A_{1g},B_{1g},B_{2g},A_{2g}$ respectively are
$3024,2212,2529,3040$ in units of $10^{-6}$. These four spaces exhaust
the inversion-even space. The larger bound for the odd block is not
needed here. There is no zero-mean requirement in (1).

For a real chemical potential $\mu$ define
$$
 L(k)=L_T(\epsilon(k)-\mu),\qquad
 L_T(x)=\frac{\tanh(x/(2T))}{2x},\qquad L_T(0)=\frac{1}{4T}.
$$
Suppose $U,T\to0$, $\mu\to\mu_*$ and $U^2\log(1/T)\le c_2$. We claim
that eventually
$$
 \int \frac{|b|^2}{L}\,dk+\langle b,Vb\rangle>0
 \qquad
 \left(0\ne b\in L^2_{\rm ev}(dk),\quad\int f b\,dk=0\right).
 \tag{2}
$$
Here $dk$ is normalized Haar measure on the torus. The orthogonality
in (2) is taken in the unweighted torus measure.

To prove this, put $\ell=\log(1/T)$ and $d\lambda=L\,dk/\ell$.
Then $\lambda$ converges weakly to $d\sigma$ supported on $F$.
Indeed on any fixed small regular band about $\mu_*$ the scalar
weight $L_T(e-\mu)$ integrates in energy to $\ell+O(1)$, uniformly
once $\mu$ is in the middle half of that band. This follows by
integrating on both sides of $\mu$ as in [ASYMPTOTIC.md, §2](ASYMPTOTIC.md).
Outside the band the normalized weight has vanishing mass. The
coarea integrals of a continuous test function are continuous in
energy on the band. Shrinking the band proves the claimed limit.
No rate of approach of $\mu$ to $\mu_*$ is required.

Normalize $b$ by $\int |b|^2/L\,dk=1$ and put
$g=\sqrt{\ell}\,b/L$. Then $\int |g|^2d\lambda=1$ and
$\int f g\,d\lambda=0$. The constant kernel $U$ is nonnegative as
a quadratic form. Thus the left side of (2) is bounded below by
$$
 1+U^2\ell
 \iint\chi_{\nu,T}(k+k')\overline{g(k)}g(k')\,
                      d\lambda(k)d\lambda(k').
 \tag{3}
$$
Along any sequence of such normalized vectors the complex measures
$g\,d\lambda$ have bounded total variation. Pass to a weakly convergent
subsequence. Its limit is $v\,d\sigma$ for an even $v$ of norm at most
one satisfying (1), since for each continuous test function $h$ the
limiting integral is bounded in absolute value by
$(\int_F |h|^2d\sigma)^{1/2}$. This identifies $v$ by density and
Hilbert-space duality. The double integral converges to
$\langle v,K_*v\rangle$, by uniform convergence of the bubbles
from [ARCS.md, §2](ARCS.md) and uniform approximation of the limiting
continuous kernel by finite sums of separated continuous functions.
Thus the limit inferior of (3) is at least $1-c_2\rho>0$, by (1).
Applying this argument to a would-be sequence violating (2)
proves the claim. If instead $T$ is bounded below by a positive
constant, (2) follows uniformly in $\mu$ from $1/L\ge4T$ and
$\langle b,Vb\rangle\ge -U^2\|b\|_2^2$ by [BCS.md, §4](BCS.md).

## 2. Pointwise equation at the actual minimizer

Choose any minimizing pair $(\gamma,\alpha)$ and set $\Delta=V\alpha$.
The existence proof in [BCS.md, §1](BCS.md) applies. The function
$\Delta$ is even and $\|\Delta\|_\infty\le (U+U^2)/2$, by
$|\alpha|\le1/2$, positivity of $\chi$ pointwise and the row integral
bound in [BCS.md, §4](BCS.md).

Write $N$ for the kinetic and entropy terms of the functional.
The same state minimizes the convex functional
$$
 N(\gamma',\alpha')+2\operatorname{Re}\langle\alpha',\Delta\rangle
 \tag{4}
$$
at the prescribed density. Indeed along a segment from the minimizing
state to any competitor the change in the original functional is
bounded above by the segment parameter times the change in (4), plus
the parameter squared times $\langle\alpha'-\alpha,V(\alpha'-\alpha)\rangle$.
The first bound uses convexity of $N$ and the second term is exact.
A strict decrease in (4) would contradict minimality for a sufficiently
short segment.

For fixed $\Delta$ subtract $2\mu\int\gamma'\,dk$ from (4).
At a single momentum put $\xi=\epsilon-\mu$, $u=\gamma'-1/2$,
$z=\alpha'$ and $E=(\xi^2+|\Delta|^2)^{1/2}$. Apart from a constant,
minimize
$$
 2\xi u+2\operatorname{Re}(\bar z\Delta)+2T h(u^2+|z|^2)
 \quad\text{on}\quad u^2+|z|^2\le1/4,
$$
with $h$ as in [BCS.md, §1](BCS.md). At a fixed radius $r$ the
minimum of the linear part is $-2Er$. Since
$r h'(r^2)=\operatorname{artanh}(2r)$, the optimal radius is
$\tfrac12\tanh(E/(2T))$. The unique pointwise minimizer is
$$
 u=-\xi L_T(E),\qquad z=-\Delta L_T(E).
 \tag{5}
$$
This includes $E=0$, when the radius vanishes.

For fixed $T>0$ the integral of $2(u+1/2)$ from (5) is continuous
and strictly increasing in $\mu$, with limits zero and two.
Indeed $\xi\tanh(E/(2T))/E$ is strictly increasing in $\xi$ for
fixed $|\Delta|$, including $|\Delta|=0$ by continuity at $\xi=0$.
Thus there is a unique $\mu$ giving density $7/8$. The solution (5)
is admissible and even, so by (4) and pointwise uniqueness it agrees
almost everywhere with the original minimizer. This $\mu$ enforces
the number constraint with $\Delta$ fixed. It need not coincide with
the bubble parameter $\nu$ or the free chemical potential.

Along every sequence $U,T\to0$ these $\mu$ tend to $\mu_*$. At each
fixed trial chemical potential near $\mu_*$, the uniform bound on
$\Delta$ and (5) imply convergence of the occupation to the free
zero-temperature step off the corresponding level set of measure
zero. Dominated convergence gives convergence of the count. Bracketing
$\mu_*$ between two arbitrarily close fixed trial values and using
monotonicity proves the assertion, since the free count is strictly
increasing there.

## 3. Positivity and equality cases

For the actual minimizer set $y=(\gamma-1/2)^2+|\alpha|^2$ and let
$W$ be multiplication by
$$
 2Th'(y)=1/L_T(E)\ \ge\ 1/L_T(\xi).
$$
The equality follows from (5), and the inequality follows since
$\tanh x/x$ decreases on $x>0$. At fixed $T>0$ the multiplier is
bounded, even and strictly positive. Equation (5) gives
$$
 W(\gamma-1/2)=-\xi,\qquad (W+V)\alpha=0 .
 \tag{6}
$$
By (2), $W+V$ is strictly positive as a form on the even hyperplane
$\int fb\,dk=0$ for all sufficiently small $U$ in the theorem's
range, uniformly over minimizers. Otherwise take a violating sequence
and pass to a subsequence on which either $T\to0$ or $T$ is bounded
away from zero, using Section 2 in the former case.

If $\alpha\ne0$, (6) therefore forces $\int f\alpha\,dk\ne0$.
Every even vector is a multiple of $\alpha$ plus a vector in the
hyperplane. The multiple has zero form and zero cross term by (6).
Consequently $W+V$ is positive semidefinite on the entire even
space, with kernel exactly the line spanned by $\alpha$.

For any other admissible even state let $\delta\gamma=\gamma'-\gamma$
and $\delta\alpha=\alpha'-\alpha$. Use the convex tangent inequality
for $h$ at the actual $y$. Expanding the squares, the linear terms
cancel by (6) and the equal densities. This yields
$$
 \mathcal F(\gamma',\alpha')-\mathcal F(\gamma,\alpha)
 \ge \int W|\delta\gamma|^2\,dk+
          \langle\delta\alpha,(W+V)\delta\alpha\rangle .
$$
Thus every other minimizer has the same $\gamma$ and $\alpha'$ is a
multiple of $\alpha$. Equality in the tangent step requires
$(\gamma'-1/2)^2+|\alpha'|^2=y$ almost everywhere by strict convexity
of $h$, so the multiple has modulus one. If no minimizer has nonzero
$\alpha$, the free normal state is unique by [BCS.md, §1](BCS.md).
This covers both possibilities.

Every square symmetry maps a minimizer to a minimizer. Hence $\gamma$
is invariant and a nonzero $\alpha$ changes by a constant phase.
Testing against $f$ fixes that phase to the character of $f$ since
$\int f\alpha\,dk\ne0$. This is exactly $B_{1g}$. Complex conjugation
also preserves the functional, so fixing the phase by
$\int f\alpha\,dk>0$ gives a real representative.

Finally, throughout the smaller window with lower endpoint $c_1$,
the lowest linearized value in the $B_{1g}$ space is
$U^2\log(1/T)(-\kappa+o(1))$ by [ASYMPTOTIC.md, (5)](ASYMPTOTIC.md).
It is strictly below $-1$ for sufficiently small $U$ by $c_1\kappa>1$.
The fixed-density criterion of [BCS.md, §5](BCS.md) rules out the
normal state. This proves all the assertions.
