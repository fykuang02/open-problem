# Explicit full-band pairing in a specified second-order BCS functional

This note uses the four arcs of [ARCS.md](ARCS.md). We give a
variational theorem at **exactly fixed mean density** $7/8$ on the
whole momentum torus, including zero temperature. The interaction is
an explicitly defined static, second-order effective kernel. No estimate
of the error resulting from replacing the Hubbard interaction by this
kernel is made. The bounds below are **not bounds on the Hubbard
condensation energy or transition temperature**.

## 1. Definitions and statements

Write $dk$ for normalized Haar measure on $\mathbb T^2$,
$\epsilon(k)=-2(\cos k_1+\cos k_2)$, and $\mu_f(T)$ for the free
chemical potential at density $7/8$ including both spins. At zero
temperature it is defined by the integrated density of states.
The free density is strictly increasing at this level, by the density
formula in [ARCS.md, §2](ARCS.md) or by strict increase of the Fermi
function in the chemical potential. Use

$$
 0\le T\le10^{-4},\qquad U>0,\qquad
 \nu\in[-0.25,-0.224],\qquad
 V_{\nu,T}(k,k')=U+U^2\chi_{\nu,T}(k+k').
 \tag{1}
$$

Here $\chi$ is the one-spin divided difference of the **bare**
dispersion in [ARCS.md, (1)](ARCS.md), with its specified
zero-temperature limit. The primary choice is $\nu=\mu_f(T)$.
The estimates in this note allow the bubble parameter $\nu$ to vary
independently in the displayed interval, including a supporting chemical
potential from [ARCS.md, §6](ARCS.md) when $0<U\le 3\cdot10^{-6}$.
The bubble parameter is fixed while minimizing. In particular choosing
an interacting $\nu$ does not change the bare dispersion or the
fixed-density constraint.

On even measurable $\gamma(k)\in\mathbb R$ and
$\alpha(k)\in\mathbb C$ impose

$$
 0\le \Gamma(k)=
 \begin{pmatrix}\gamma(k)&\alpha(k)\\\overline{\alpha(k)}&1-\gamma(k)\end{pmatrix}
 \le 1,\qquad 2\int\gamma(k)\,dk=7/8 .
$$

These conditions prescribe an average density, without projection
onto a fixed particle number in a finite Fock space. Define

$$
 \mathcal F_{U,T,\nu}(\Gamma)
 = 2\int\epsilon(k)\gamma(k)\,dk
 +2T\int\operatorname{tr}[\Gamma(k)\log\Gamma(k)]\,dk
 +\iint\overline{\alpha(k)} V_{\nu,T}(k,k')\alpha(k')\,dk\,dk'
 \tag{2}
$$

with $0\log0=0$. The factors of two in (2) fix the normalization
of the linearized kernel. Denote by $F_B$ the minimum over the
$B_{1g}$ class, meaning $\gamma$ invariant under the square group
and $\alpha$ even in each coordinate and odd under interchange.
Denote by $F_{\rm ev}$ the unrestricted even minimum and by $F_N(T)$
the normal minimum $\alpha=0$. The normal minimizer is the free
distribution $\gamma_0=f_T(\epsilon-\mu_f(T))$ with the step function
at zero. This follows by pointwise minimization after subtracting
$2\mu_f(T)\int\gamma$. It belongs to both classes.

**Theorem.** Set
$$
 r=10^{-4},\qquad J=971/U^2+2,\qquad \delta=r e^{-J}.
$$
Then for $0\le T\le\delta/10$,

$$
 F_N(T)-F_{\rm ev}\ \ge\ F_N(T)-F_B\ >\ 0.03\,\delta^2,
 \qquad
 \|\alpha\|_{L^2(dk)}>\sqrt{0.03}\,\delta/U
 \tag{3}
$$

for every minimizer in either class. The second assertion does not
identify the symmetry of the unrestricted minimizer. For the longer
positive-temperature range
$0<T\le r\exp(-1-971/U^2)$ the normal state is linearly unstable in
the $B_{1g}$ sector and both minima are strictly below $F_N(T)$.

Existence follows from weak compactness in $L^2(dk)$ of the bounded,
convex, strongly closed constraint sets (use real and imaginary parts).
The entropy term is convex and weakly lower semicontinuous. Indeed with
$y=(\gamma-1/2)^2+|\alpha|^2$ the trace is
$$
 h(y)=\sum_{\pm}(1/2\pm\sqrt y)\log(1/2\pm\sqrt y).
$$
It is continuous up to $1/4$ and increasing and convex, by
$h'(y)=2\sum_{j\ge0}(4y)^j/(2j+1)$ for $0\le y<1/4$.
The integral is strongly continuous on the admissible set by boundedness
and convergence in measure. Convexity then gives weak lower
semicontinuity. The kernel in (1) is continuous at each fixed $T$ by
[ARCS.md, §2](ARCS.md), so the interaction operator is compact and its
quadratic form is weakly continuous on bounded sets.

## 2. Four regions on the torus

Let $I=[-0.25,-0.224]$. At every energy $e\in I$ the four Fermi arcs
of [ARCS.md, §3](ARCS.md) have equal mass exceeding
$$
 m_*=\frac{0.144}{4\pi^2\cdot0.505}>0.0072
$$
for the measure $d\sigma_e=d\ell/((2\pi)^2|\nabla\epsilon|)$.
Shorten each arc symmetrically to mass exactly $m_*$. This is possible
with a continuous cutoff in its coordinate $|y|$, since the mass is
continuous in both arguments and strictly increasing in the cutoff
from zero. The four shortened arcs at each energy are disjoint and
are mapped into one another by the square group.

The pointwise upper and lower bounds on $\chi_{\nu,T}(k+k')$ in
[ARCS.md, §§3–5](ARCS.md) apply also when $k$ and $k'$ lie on arcs
of **different energies** in $I$. In those proofs each occurrence of
$\arccos(\cos y+e/2)$ lies in $(0.477,0.528)$, with cosine in
$[0.864,0.888]$. Opposite-sign arcs on the same axis use only the
difference of two such angles, at most $0.051<2\cdot0.144$ in
absolute value. The other same-axis estimate uses their mean and the
cross-axis estimate uses one angle with one transverse coordinate in
each direction. These are independent bounds. The integration energy
in the bubble is controlled by $|\mathcal E-\nu|\le0.002$ and its
tail estimate, independently of the two arc energies.

Put $\eta=0.000021$ and
$$
 \kappa_0=2(0.3300-\eta)-(0.2960+\eta)-(0.2212+\eta),\qquad
 \kappa_0m_*>0.00103=:c_0.
$$
For any real $\alpha$ supported on the four swept regions, nonnegative
on the two horizontal-axis regions and nonpositive on the two
vertical-axis regions, with the same integrated absolute value $b$
on each, the constant repulsion contributes zero. Four ordered
same-region terms, four opposite-sign regions on the same axis
(the signs here label the arc coordinates), and eight cross-axis
terms give

$$
 \langle\alpha,V_{\nu,T}\alpha\rangle\le-4\kappa_0 U^2 b^2 .
 \tag{4}
$$

For all temperatures under consideration, §6 of the arc proof gives
$-0.249<\mu_f(T)<-0.225$. In particular
$[\mu_f(T)-r,\mu_f(T)+r]\subset I$.
The coarea formula on these regular shells is $dk=de\,d\sigma_e$.

## 3. A pure trial state, including zero temperature

Use $\mu_*=\mu_f(0)$ and set $\xi=\epsilon-\mu_*$, $x=|\xi|$.
On the shortened regions with $\delta\le x\le r$ put
$$
 \alpha=\pm\frac{\delta}{2x},\qquad
 \gamma=\frac{1-\operatorname{sgn}(\xi)\sqrt{1-4|\alpha|^2}}2 ,
$$
with the signs of (4). Elsewhere use the zero-temperature free sea.
This state is in the $B_{1g}$ class and $\Gamma$ is a rank-one
projection almost everywhere. The equal arc masses above and below
$\mu_*$ make the number gain and loss cancel exactly at every $x$.
Thus its entropy term vanishes at any temperature and the kinetic
energy difference can be computed with $\epsilon$ replaced by $\xi$.

The excess contribution per momentum in the patches is
$x(1-\sqrt{1-\delta^2/x^2})$. Since
$1-\sqrt{1-z}=z/2+z^2/(2(1+\sqrt{1-z})^2)\le z/2+z^2/2$,
integrating the two sides of the sea gives excess at most
$4m_*\delta^2(J+1/2)$. Each $b=m_*\delta J$ in (4), hence

$$
 \mathcal F_{U,T,\nu}(\Gamma)-F_N(0)
 <4m_*\delta^2(J+1/2-c_0U^2 J^2)
 <-6m_*\delta^2.
$$

Indeed $c_0\cdot971>1$ and $J(c_0U^2 J-1)>2$.

For $T>0$ the normal minimum is bounded below by the unconstrained
grand minimum at $\mu_*$ plus $\mu_*\,7/8$. Thus
$$
 F_N(0)-F_N(T)
 \le 2T\int\log(1+e^{-x/T})\,dk
 \le 4(0.2212)T^2+2T e^{-r/T}\le T^2
 \quad(0<T\le r/20).
$$
The middle estimate uses the one-spin density of states at
$|\epsilon-\mu_*|\le r$, bounded by $0.2212$ by (7) of the arc proof
at $q=0$. For the last inequality $e^{-r/T}/T$ is increasing up to
$T=r$. Since $\delta/10<r/20$ and $6m_*-0.01>0.03$, this proves
the free-energy estimate in (3).

## 4. Size of a minimizing pair field

We give a uniform norm estimate on the torus. Let $\rho$ be the
one-spin probability density of $\epsilon(k)$ extended by zero off
$[-4,4]$. Equations (4) and (5) of the arc proof give
$$
 \rho(e)\le\frac{2+\log(4/|e|)}{2\pi^2}\quad (0<|e|\le4),\qquad
 \pi\|\rho\|_2^2\le20/\pi^3<1 .
$$
Here $\log 4+1/2<2$ and
$\int_0^1(2-\log x)^2\,dx=10$.
For independent uniform $p,q$, the pair $p,p+q$ is independent
uniform. At $0<t<1$ the density of
$(1-t)\epsilon(p)+t\epsilon(p+q)$ is bounded by
$\|\rho\|_2^2/\sqrt{t(1-t)}$ by Cauchy-Schwarz applied to its
convolution. Integrating the positive divided-difference representation
of $\chi$ against this density and then integrating $t$ gives
$$
 0\le\int\chi_{\nu,T}(q)\,dq\le\pi\|\rho\|_2^2<1.
$$
At $T=0$ use the limit of the same estimate. The row and column
integrals are constant, so the operator on $L^2(dk)$ with kernel
$\chi_{\nu,T}(k+k')$ has norm less than one. The repulsive constant
kernel is positive semidefinite, and removing $\alpha$ can only
decrease the normal part of (2) by monotonicity of $h$. Consequently
$\mathcal F_{U,T,\nu}(\Gamma)\ge F_N(T)-U^2\|\alpha\|_2^2$,
giving the second assertion of (3).

## 5. Finite-temperature linearized criterion

For $T>0$ write
$$
 \xi_T(k)=\epsilon(k)-\mu_f(T),\qquad
 L_T(k)=\frac{\tanh(\xi_T(k)/(2T))}{2\xi_T(k)},\qquad
 A_T=L_T^{1/2} V_{\nu,T}L_T^{1/2}
$$
with $L_T=1/(4T)$ at zero argument. In either class,
$F<F_N(T)$ holds **if and only if** $\inf\operatorname{spec} A_T<-1$
on the corresponding pair space.

Indeed the tangent inequality for $h$ at
$y_0=(\gamma_0-1/2)^2$ and $2T h'(y_0)=1/L_T$ implies
$$
 \mathcal F_{U,T,\nu}(\Gamma)-F_N(T)
 \ge \int\frac{(\gamma-\gamma_0)^2+|\alpha|^2}{L_T}\,dk
   +\langle\alpha,V_{\nu,T}\alpha\rangle .
$$
The terms linear in $\gamma-\gamma_0$ cancel by the number constraint
and $(\gamma_0-1/2)/L_T=-\xi_T$. Conversely if $A_T$ has a direction
strictly below $-1$, it has a bounded such direction $\psi$ by density,
or by continuity of the kernel. Keep $\gamma=\gamma_0$ and set
$\alpha=t\sqrt{L_T}\psi$. At fixed positive $T$ the free state stays
a positive distance from the positivity boundary, so this is admissible
for small $t$ and the quadratic Taylor coefficient of (2) is
$\langle\psi,(1+A_T)\psi\rangle<0$. This criterion uses the full
momentum measure and has no shell truncation.

For an explicit test let $g$ be the signs of the four shortened
regions inside $|\xi_T|\le r$, zero elsewhere. For
$\psi=\sqrt{L_T}\,g$ formula (4) with $\alpha=L_T g$ gives
$$
 \frac{\langle\psi,A_T\psi\rangle}{\|\psi\|^2}
 \le-\kappa_0m_*U^2 Z_T,\qquad
 Z_T=\int_0^r \frac{\tanh(x/(2T))}{x}\,dx
 \ge \log(r/T)-2/e
$$
when $T\le r$. For the last step integrate from $T$ to $r$ using
$\tanh(x/(2T))\ge1-2e^{-x/T}$. At
$0<T\le r\exp(-1-971/U^2)$ this quotient is strictly below $-1$,
proving the remaining assertion.

## Checks

Run the standard-library script `python -IBSO check_bcs.py` beside
[verify_h18.py](verify_h18.py). It reruns the arc checks and verifies
the scalar inequalities used above with rational arithmetic. The
functional and spectral arguments are analytic.
