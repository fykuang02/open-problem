# Exact logarithmic scales of the full-band second-order functional

We use precisely the functional, normalization, two symmetry classes
and fixed **mean** density of [BCS.md](BCS.md). This note proves the
weak-coupling exponent for that functional, including the unrestricted
even class and the effect of its repulsive constant kernel. A transfer
of these exponents to the original Hubbard Hamiltonian would require
additional estimates on the effective description.

## 1. Surface coefficient and limits

Let $\mu_*=\mu_f(0)$, $F=F_{\mu_*}$, and
$d\sigma=d\ell/((2\pi)^2|\nabla\epsilon|)$ on $F$. Put
$$
 (K_* h)(p)=\int_F \chi_{\mu_*,0}(p+p')h(p')\,d\sigma(p').
$$
For $X=B$ let $\mathcal H_B$ consist of the $B_{1g}$ functions on $F$.
For $X={\rm ev}$ let $\mathcal H_{\rm ev}$ consist of inversion-even
functions on $F$. Define
$$
 -\kappa_X=\min_{\substack{h\in\mathcal H_X,\ \|h\|_2=1\\
                          \int_F h\,d\sigma=0}}
                 \langle h,K_*h\rangle .
 \tag{1}
$$
The zero-integral condition is automatic for $B_{1g}$. By
[ARCS.md](ARCS.md), $\kappa_{\rm ev}\ge\kappa_B>0.00103$.
The stronger [full-curve certificate](SPECTRUM.md) implies
$\kappa_{\rm ev}=\kappa_B=\kappa\in(0.007577,0.009059)$ and
simplicity. Thus the symmetry hypotheses in §§6–7 below are met.
The compression of $K_*$ to each closed constrained space is compact
self-adjoint. A negative minimum is attained by a real continuous
function, since the kernel is real and continuous and the symmetry
and mean projections preserve continuity.

Let the bubble parameter $\nu(U,T)\in[-0.25,-0.224]$ satisfy
$\nu(U,T)\to\mu_*$ as $U,T\to0$. In particular one can use
$\mu_f(T)$, or any choice from the interacting supporting interval of
[ARCS.md, §6](ARCS.md) at sufficiently small $U$.
For the latter, the free pressures at $T$ and zero differ uniformly
by at most $2T\log 2$, and the interaction changes the pressure by
at most $U$. Thus a limit of supporting chemical potentials has
$7/8$ in the subgradient of the zero-temperature free pressure, by
passing the supporting inequality to the limit. This determines
$\mu_*$ uniquely.

Write $D_X(U,T)=F_N(T)-F_X(U,T,\nu(U,T))$ and define
$$
 T_X(U)=\sup\{0<T\le10^{-4}: D_X(U,T)>0\}.
$$
The set is nonempty by [BCS.md](BCS.md).
We use a supremum to avoid assuming monotonicity or continuity of the
temperature-dependent kernel along an arbitrary choice of $\nu$.

**Theorem.** With energy measured in units of hopping,
$$
 \lim_{U\downarrow0} U^2\log T_X(U)=-1/\kappa_X .
 \tag{2}
$$
For $T=0$, and more generally along any low-temperature path with
$\liminf_{U\downarrow0} U^2\log(1/T)>1/\kappa_X$ (interpret the
logarithm as $+\infty$ at zero), one has
$$
 \lim U^2\log D_X(U,T)=-2/\kappa_X .
 \tag{3}
$$
For **any** minimizers in class $X$ on these paths,
$$
 \lim U^2\log\|\alpha\|_1
 =\lim U^2\log\|\alpha\|_2^2
 =\lim U^2\log\|V_{\nu,T}\alpha\|_\infty
 =-1/\kappa_X .
 \tag{4}
$$

The norms in (4) are on the momentum torus. If the most negative
even surface mode after removal of the constant belongs to $B_{1g}$,
then $\kappa_B=\kappa_{\rm ev}$ and the logarithmic scales agree.
Equality of these scales would not on its own prove the symmetry of
all nonlinear minimizers.

## 2. Concentration of the linearized measure

For an auxiliary temperature $\tau>0$ define
$$
 L_\tau(k)=\frac{\tanh((\epsilon(k)-\mu_f(\tau))/(2\tau))}
                 {2(\epsilon(k)-\mu_f(\tau))},\qquad
 d\lambda_\tau(k)=L_\tau(k)\,dk/\log(1/\tau)
$$
for small $\tau$, with the continuous value at zero argument.
The free chemical potential satisfies
$|\mu_f(\tau)-\mu_*|\le C\tau$. Indeed the free density at chemical
potentials in a small compact interval about $\mu_*$ changes by
$O(\tau)$ on smoothing the step, using
$|f_\tau(x)-\mathbf1_{\{x<0\}}|\le e^{-|x|/\tau}$ and the bounded
density of states there. The zero-temperature density has a positive
lower derivative bound in that interval by regularity of its levels.
First bracket the chemical potential between the two endpoints, then
apply this derivative bound.

For a fixed small $h_0>0$, use regular coordinates
$(p,z)\mapsto\Phi_z(p)$ with $p\in F$ and
$\epsilon(\Phi_z(p))=\mu_*+z$ for $|z|\le h_0$. These are given by
the flow of $\nabla\epsilon/|\nabla\epsilon|^2$ on the regular band.
The band is compact with gradient bounded away from zero, so the
flow exists there, is invertible by reversing $z$, and respects the
square symmetries. The coarea formula is
$$
 dk=J(p,z)d\sigma(p)\,dz,\qquad J(p,0)=1,\qquad J(p,z)=1+O(|z|)
$$
with $J$ smooth, positive and square-invariant.

Then $\lambda_\tau$ converges weakly to $d\sigma$ supported on $F$.
Away from $F$ at fixed positive energy distance the mass tends to
zero. In any fixed small energy neighborhood, the integral in energy
of the scalar $L_\tau$ is $\log(1/\tau)+O(1)$, by centering at
$\mu_f(\tau)$, using $\tanh(x/(2\tau))\le\min(1,x/(2\tau))$ for
$x>0$ and the lower integral bound of [BCS.md, §5](BCS.md).
The preceding coordinates and uniform continuity of a continuous test
function now give the claimed limit, including the unit coefficient
in front of the logarithm.

## 3. The constant repulsion and the limiting Rayleigh quotient

Allow any real even square-invariant bubbles $b$ converging uniformly
to $\chi_{\mu_*,0}$ as $U,\tau\to0$, with symmetric kernel
$b(k+k')$. In applications below $b=\chi_{\nu,T}$ with $T$ possibly
different from $\tau$. The required uniform convergence follows from
[ARCS.md, §2](ARCS.md) by joint continuity and uniform integrability.
Write $V_b(k,k')=U+U^2 b(k+k')$ and let
$\mathcal X$ denote the corresponding torus pair space.
We claim
$$
 \frac{\inf\operatorname{spec}_{\mathcal X}
       (L_\tau^{1/2} V_b L_\tau^{1/2})}
      {U^2\log(1/\tau)}\longrightarrow -\kappa_X .
 \tag{5}
$$

Indeed the unitary change of unknown
$\psi(k)=\sqrt{L_\tau(k)/\log(1/\tau)}\,g(k)$ transforms the quotient
into the infimum, over $g$ of norm one in $L^2(d\lambda_\tau)$ with
the specified symmetry, of
$$
 U^{-1}\left|\int g\,d\lambda_\tau\right|^2+
 \iint\overline{g(k)}\, b(k+k')\,g(k')\,
        d\lambda_\tau(k)d\lambda_\tau(k').
 \tag{6}
$$
For an upper bound, extend a real surface minimizer continuously by
the normal flow with an even continuous cutoff equal to one at zero
and vanishing near the boundary of the band. In the even class subtract
the constant $\int g\,d\lambda_\tau/\int d\lambda_\tau$ from the
extension $g$. This constant
tends to zero. In $B_{1g}$ symmetry already makes the integral vanish.
After normalization the repulsion costs exactly zero and the second
term tends to $-\kappa_X$.

For a lower bound take a sequence of nearly minimizing unit vectors.
The measures $g\,d\lambda_\tau$ have bounded total variation by
Cauchy-Schwarz. Along a subsequence they converge weakly to a measure
$\zeta$. For every continuous $f$,
$$
 \left|\int f\,d\zeta\right|\le
 \left(\int_F |f|^2\,d\sigma\right)^{1/2}.
$$
By density and the Hilbert-space representation of bounded linear
functionals this means $\zeta=g_*d\sigma$, with $\|g_*\|_2\le1$ and the
same symmetry. The second term of (6) converges to the corresponding
surface form, by uniform kernel convergence and uniform approximation
of a continuous kernel by finite sums of products of continuous
functions of each variable. In particular it is bounded. The first
term is nonnegative and bounded on this sequence, so
$\int g\,d\lambda_\tau=O(\sqrt U)$, giving
$\int g_*d\sigma=0$. The limit inferior of (6) is therefore at least
$-\kappa_X\|g_*\|_2^2\ge-\kappa_X$. This proves (5) without dropping
a first-order term in an unconstrained sector.

For $0<\eta<1$ put
$$
 \tau_-=\exp\!\left(-\frac{1+\eta}{\kappa_X U^2}\right),\qquad
 \tau_+=\exp\!\left(-\frac{1-\eta}{\kappa_X U^2}\right).
$$
With $T=\tau_-$ and $b=\chi_{\nu,T}$, the lowest linearized value
tends to $-(1+\eta)$, hence pairing is favorable by
[BCS.md, §5](BCS.md). For all $T\ge\tau_+$ up to $10^{-4}$ the normal
state is stable once $U$ is sufficiently small. Otherwise select a
countersequence. If $T\to0$, (5) bounds the lowest value below by
$-(1-\eta)+o(1)$. If $T$ is bounded away from zero on a subsequence,
$L_T$ is bounded and the bubble operator has norm at most one by
[BCS.md, §4](BCS.md), so its negative part after multiplication by
$U^2$ vanishes. These alternatives rule out the countersequence and
prove (2) by letting $\eta$ decrease to zero.

## 4. Lower bound on the energy gain by a density-preserving trial

Fix a path as in (3), choose $\eta>0$ sufficiently small that
$T=o(\tau_-)$, and take a real continuous normalized minimizer $v$
in (1). Put $\delta=h_0\tau_-$, $L=\log(h_0/\delta)$.
For $\delta\le x\le h_0$ and the two signs set
$$
 w_\pm(p,x)=\frac{a^2\delta^2 v(p)^2}{4x^2 J(p,\pm x)},\qquad
 \gamma(\Phi_x(p))=w_+,\qquad
 \gamma(\Phi_{-x}(p))=1-w_- ,
$$
$$
 \alpha(\Phi_{\pm x}(p))=
 \frac{a\delta v(p)}{2x\sqrt{J(p,\pm x)}}\sqrt{1-w_\pm(p,x)} .
$$
Here $a>0$ is fixed sufficiently small that $w_\pm\le1/2$ uniformly,
possible because $v$ is bounded and $J$ has a positive minimum.
Elsewhere use the zero-temperature normal sea. The state is in the
specified symmetry class, has zero entropy, and its density is exact
because $w_+J(p,x)=w_-J(p,-x)$ at each $(p,x)$. Its kinetic excess
over $F_N(0)$ is exactly $a^2\delta^2 L$, by integrating $2xw_\pm$
with the two Jacobians and using $\int_F v^2d\sigma=1$.

The signed measures $\alpha(k)\,dk/(a\delta L)$ converge weakly to
$v\,d\sigma$ with bounded total variation. In the coordinates of
Section 2 this follows from the logarithmic average $dx/(Lx)$ on
$[\delta,h_0]$, since
$$
 \left|\sqrt{J(p,\pm x)}\sqrt{1-w_\pm(p,x)}-1\right|
 \le C(x+\delta^2/x^2).
$$
The right side integrates to $O(1/L)$ in that average. In particular
the zero surface mean gives the stronger bound
$|\int\alpha\,dk|\le C\delta$. The repulsive part therefore costs
at most $CU\delta^2$. The remaining interaction energy equals
$U^2 a^2\delta^2 L^2(-\kappa_X+o(1))$ by the same product-measure
argument as in (6). Since $U^2 L=(1+\eta)/\kappa_X$, the total
excess over $F_N(0)$ is
$$
 a^2\delta^2 L(-\eta+o(1)).
$$
The normal free-energy correction is at most $T^2=o(\delta^2)$ by
[BCS.md, §3](BCS.md). This gives the lower bound
$D_X(U,T)\ge(\eta/2)a^2\delta^2 L$ for small $U$.

## 5. A stable auxiliary temperature and matching upper bounds

On the same path freeze the actual bubble $b=\chi_{\nu(U,T),T}$.
Use $\tau_+$ only for the entropy coefficient and free weight in the
auxiliary functional. By (5),
$$
 1+L_{\tau_+}^{1/2}V_bL_{\tau_+}^{1/2}\ \ge\ (\eta/2)I
$$
on the desired symmetry space at small $U$. Thus for every admissible
state the tangent bound of [BCS.md, §5](BCS.md) at this auxiliary
temperature gives
$$
 F_N(\tau_+)+(\eta/2)\int |\alpha|^2/L_{\tau_+}\,dk
 \le\mathcal F_{U,T,\nu(U,T)}(\Gamma).
$$
Indeed increasing $T$ to $\tau_+$ at fixed interaction decreases
the entropy contribution, and $T\le\tau_+$ eventually.
For an actual minimizing state use $F_N(T)\le F_N(0)$ to conclude
$$
 D_X(U,T)+(\eta/2)\int |\alpha|^2/L_{\tau_+}\,dk
 \le F_N(0)-F_N(\tau_+)\le\tau_+^2 .
 \tag{7}
$$
The bounds of Sections 4 and 5 as $\eta\downarrow0$ prove (3).

Since $L_{\tau_+}\le1/(4\tau_+)$ and
$\int L_{\tau_+}\,dk=O(\log(1/\tau_+))$, (7) implies
$\|\alpha\|_2^2\le C_\eta\tau_+$ and
$\|\alpha\|_1\le C_\eta\tau_+\sqrt{\log(1/\tau_+)}$.
The kernel $V_b$ is bounded in absolute value by $CU$ on this path
by uniform bubble convergence. Hence
$\|V_b\alpha\|_\infty\le CU\|\alpha\|_1$.
In the reverse direction the normal part of the energy is at least
$F_N(T)$, so
$$
 D_X(U,T)\le\|\alpha\|_1\|V_b\alpha\|_\infty .
$$
Together with (3) these inequalities give (4) for both $\|\alpha\|_1$
and $\|V_b\alpha\|_\infty$.

For the remaining lower bound on $\|\alpha\|_2^2$, the tangent
inequality at the actual $T>0$ and $1/L_T\ge2|\epsilon-\mu_f(T)|$
give
$$
 -D_X(U,T)\ge\int 2|\epsilon-\mu_f(T)|\,|\alpha|^2\,dk
           +\langle\alpha,V_b\alpha\rangle .
$$
This holds also at zero since $\gamma(1-\gamma)\ge|\alpha|^2$
implies $|\gamma-\mathbf1_{\{\epsilon<\mu_*\}}|\ge|\alpha|^2$,
and the density constraint cancels the constant chemical potential.
Auxiliary stability bounds the interaction from below by
$-\int |\alpha|^2/L_{\tau_+}\,dk$.
Using $1/L_{\tau_+}\le2|\epsilon-\mu_f(\tau_+)|+4\tau_+$
from $\coth x\le1+1/x$ for $x>0$, and the chemical-potential
estimate in Section 2, gives
$D_X(U,T)\le C\tau_+\|\alpha\|_2^2$. This proves the remaining
limit in (4).

## 6. Angular shape of nonlinear minimizers

The low-temperature paths in (3) also give an angular selection
statement. Write $A=\|\alpha\|_1>0$, $s=U A$,
$L=\log(1/s)$ and $\xi=\epsilon-\mu_f(T)$. By (4),
$U^2 L\to1/\kappa_X$. Introduce the positive measure
$$
 d\lambda=
 \mathbf1_{\{|\xi|\ge s\}}\frac{dk}{2|\xi|L},
 \qquad g(k)=2|\xi|L\,\alpha(k)/A .
$$
Then $\lambda$ converges weakly to $d\sigma$ by the same coarea
argument as in Section 2. Indeed the integral of the scalar weight
over any fixed symmetric regular band enclosing $\mu_f(T)$ in its
interior tends to one when $\mu_f(T)\to\mu_*$. The complex measure
$d\zeta=\alpha(k)\,dk/A$ differs from $g\,d\lambda$ by at most $CU$
in total variation since $|\alpha|\le1/2$ and the inner band has
volume at most $Cs$.

Along any sequence of such minimizers as $U\downarrow0$ there is a
subsequence and a continuous, possibly complex, minimizing eigenfunction
$v$ of (1), now normalized by $\int_F |v|\,d\sigma=1$, such that
$$
 \int |g-\widetilde v|^2\,d\lambda\to0,\qquad
 \|d\zeta-\widetilde v\,d\lambda\|_{\rm TV}\to0 .
 \tag{8}
$$
Here $\widetilde v$ is any continuous extension of $v$ to the torus,
for instance the symmetry-preserving extension in Section 3.
The reference measure on the right varies with the minimizer. In
particular (8) makes no claim of total variation convergence to a
singular surface measure.

To prove this, use the last energy lower bound in Section 5 and
$D_X>0$ to obtain
$$
 \frac{\|g\|_{L^2(d\lambda)}^2}{U^2 L}
 +\frac{|\int d\zeta|^2}{U}
 +\iint\chi_{\nu,T}(k+k')\,d\overline\zeta(k)d\zeta(k')\le0 .
 \tag{9}
$$
The first term retains only the outer band contribution.
The last term is bounded, so $\|g\|_2$ is bounded and
$\int d\zeta\to0$. Moreover $\int |g|\,d\lambda\to1$,
so $\|g\|_2$ is bounded away from zero. Pass to a subsequence on
which $\|g\|_2^2\to b>0$ and $d\zeta$ converges weakly. As in Section 3
its limit equals $v\,d\sigma$, with $\|v\|_2^2\le b$, zero mean and
the required symmetry. The last term of (9) converges, giving
$$
 \kappa_X b \ \le\ -\langle v,K_*v\rangle
 \ \le\ \kappa_X\|v\|_2^2\ \le\ \kappa_X b .
$$
All inequalities are equalities. Thus $v$ is a nonzero minimizing
eigenfunction of the compression, with a continuous representative.
Expand the square in (8) using $\|g\|_2^2\to b$, the weak convergence
of $g\,d\lambda$ and of $\lambda$, and $\|v\|_2^2=b$. This proves
the first assertion. Cauchy-Schwarz and the negligible inner band give
the second, which also implies $\int_F|v|\,d\sigma=1$.

In particular **if** every minimizing surface eigenfunction in the
even class belongs to $B_{1g}$, then for unrestricted even minimizers
along the above low-temperature paths,
$$
 \frac{\|\alpha-P_B\alpha\|_1}{\|\alpha\|_1}\longrightarrow0,
 \tag{10}
$$
where $P_B$ is the signed square-group average projecting onto
$B_{1g}$. Indeed the extension can be chosen in $B_{1g}$ and
$\lambda$ is square-invariant. Thus the approximating measure in
(8) is fixed by $P_B$, which is contractive in total variation.
Every sequence has such a subsequence, proving the full limit.
If the minimizing surface space is one-dimensional, the possible
normalized profiles then differ only by a constant phase. This
argument alone does not give exact pointwise symmetry at nonzero $U$.

## 7. Exact symmetry throughout a positive-temperature window

There is also a finite-coupling symmetry statement if the surface
channels are separated. Let $\kappa_\perp$ be the larger of zero
and the negative of the infimum in (1) on the even subspace
orthogonal to $B_{1g}$, retaining the zero-mean constraint. Put
$1/\kappa_\perp=+\infty$ if $\kappa_\perp=0$.
We have $\kappa_\perp<0.003894$ by [SPECTRUM.md](SPECTRUM.md),
so $\kappa_B>\kappa_\perp$. In particular one may use $c_1=132$
and $c_2=256$ since $132(0.007577)>1$ and $256(0.003894)<1$.
For any fixed numbers
$$
 1/\kappa_B<c_1<c_2<1/\kappa_\perp
$$
and all sufficiently small $U>0$, throughout
$c_1\le U^2\log(1/T)\le c_2$, **every unrestricted even minimizer**
has $\alpha\ne0$, $P_B\alpha=\alpha$ almost everywhere and
square-invariant $\gamma$. Thus $F_{\rm ev}=F_B<F_N(T)$ on this window.
The upper restriction on $\log(1/T)$ matters when other channels
are attractive. This argument does not give the same exact symmetry
at $T=0$.

Prove the assertion along arbitrary sequences in the stated window.
Pairing is favorable in the $B_{1g}$ class by (5) and the linearized
criterion. For an even minimizer decompose
$\alpha=p+b$ with $p=P_B\alpha$ and $P_B b=0$. The pair kernel
commutes with $P_B$, so the two parts have no cross term in the
interaction. One has $\|\alpha\|_2\to0$ by (4), since
$\kappa_{\rm ev}=\kappa_B$ and $c_1>1/\kappa_B$.
Thus $\|p\|_2\to0$, and $|p|\le1/2$ everywhere up to null sets.

First choose the chemical potential for the **projected** configuration.
For $\xi\in\mathbb R$, $0\le z\le1/4$ define
$$
 \phi_{\xi,T}(z)=
 \min_{u^2+z\le1/4}
 \{2\xi(u+1/2)+2T h(u^2+z)\}.
$$
Here $u=\gamma-1/2$ and $h$ is the entropy function from
[BCS.md, §1](BCS.md). At positive $T$ the minimizer is unique
by strict convexity in $u$. It is continuous in $\xi,z$ at fixed
$T$, since the feasible interval varies continuously and is compact.
The same formula shows that $\phi$ is convex in $z$ by joint
convexity on the convex feasible set. The tangent inequality at the
free state gives
$$
 \phi_{\xi,T}(z)\ge\phi_{\xi,T}(0)+z/L_T(\xi),\qquad
 L_T(\xi)=\tanh(\xi/(2T))/(2\xi).
$$
Consequently $\phi(z_2)-\phi(z_1)\ge(z_2-z_1)/L_T(\xi)$ for
$0\le z_1\le z_2\le1/4$ by monotonicity of convex secant slopes.

At $z=|p(k)|^2$ and $\xi=\epsilon(k)-\mu$, denote the optimizer
plus $1/2$ by $\gamma_p(k;\mu)$. It is square-invariant.
There exists $\mu_p\to\mu_*$ for which
$2\int\gamma_p(k;\mu_p)\,dk=7/8$. Indeed at each fixed $\mu$ near
$\mu_*$ the count tends to the zero-temperature free count.
To check this, along a further subsequence of any subsequence take
$p\to0$ almost everywhere. Away from the measure-zero level
$\epsilon=\mu$, the entropy correction tends uniformly to zero and
the feasible interval tends to $[-1/2,1/2]$, so the optimizer plus
$1/2$ tends to the occupation step. Integrate by dominated convergence.
Now bracket $\mu_*$ by two arbitrarily close fixed values and use
continuity and monotonicity of the count in $\mu$ (the latter follows
by adding the two minimizing inequalities). This establishes the claim.

Use $\xi=\epsilon-\mu_p$ in the following comparison. Average
$\phi_{\xi,T}(|\alpha|^2)$ over the eight square operations at each
$k$. Jensen gives a lower bound by $\phi_{\xi,T}$ evaluated at the
average of $|\alpha|^2$. The latter average equals $|p|^2$ plus the
average of $|b|^2$ because the signed group average of $b$ vanishes.
The secant inequality then gives, after integration, a normal-part
cost relative to the admissible state $(\gamma_p,p)$ of at least
$$
 \int |b(k)|^2 / L_T(\epsilon(k)-\mu_p)\,dk .
$$
The chemical-potential terms cancel because both densities are fixed.
The full energy difference is bounded below by this expression plus
$\langle b,V_{\nu,T}b\rangle$.

The lower-bound argument of (5) applies in the complementary symmetry
space with weight $L_T(\epsilon-\mu_p)$. It needs only $\mu_p\to\mu_*$
for weak convergence of the weighted measure, and the projection onto
that symmetry space commutes with every square-invariant weight. It
gives a normalized limit inferior at least $-\kappa_\perp$, even if
$\kappa_\perp=0$. Since $c_2\kappa_\perp<1$, the last energy
difference is strictly positive for every nonzero $b$ at sufficiently
small $U$, a contradiction to minimality. Thus $\alpha=p$.
Finally $\gamma=\gamma_p$ almost everywhere by uniqueness in the
pointwise minimization at the chosen chemical potential. This proves
the symmetry assertion.
