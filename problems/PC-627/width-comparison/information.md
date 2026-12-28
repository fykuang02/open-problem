# Susceptibility response and return probabilities in a correlation box

Consider the zero-field nearest-neighbour Ising ferromagnet of
[Planes](../fixed-ratios/planes.md), with one term $K_i\sigma_z\sigma_{z+e_i}$
per undirected bond. Work in the subcritical state on $\mathbb Z^3$, at
$K=\beta J$ with positive $J$. Write $s=\chi=\sum_x G(x)$ and set
$$
 L_i=\max(1,\xi_i),\qquad V=\prod_i L_i,\qquad
 d(x)=\max_i |x_i|/L_i .
$$
Here $\xi_i$ is the axial exponential length. All derivatives in the coupling
vector are evaluated at this state. Bounds below hold for $s\ge 2$ with
constants uniform on compact sets of positive shapes. The cutoff keeps the
couplings in a bounded positive interval. For small couplings a uniform
high-temperature path sum bounds $\chi$ by $1+O(\beta)$, and comparison
with the smallest isotropic coupling bounds $\beta_c$ from above.

Write $p$ for pressure per site and
$$
 \Gamma_{ij}=\partial_i\partial_j p
 =\sum_z\operatorname{Cov}(\sigma_0\sigma_{e_i},\sigma_z\sigma_{z+e_j}),
 \qquad U(\beta)=\sum_i J_i G(e_i).
$$
In particular $U'=J^\top\Gamma J$. These identities follow by free
exhaustion, uniqueness, and the summable pair-covariance bound in
[Currents §4](../fixed-ratios/current.md). Equivalently, first identify
$\partial_i p=G(e_i)$ by averaging the finite-volume first derivatives
and integrating on compact subcritical segments. Then differentiate
the single local pair, using the same bound at a slightly larger
subcritical coupling vector for domination.

## 1. Two estimates

For **every signed direction** $h\in\mathbb R^3$,
$$
 \boxed{\quad |h\cdot\nabla\log\chi|^2\le C V\,h^\top\Gamma h .\quad}  \tag{1}
$$
This concerns the bulk covariance matrix, including cancellations between
the three orientations. No enlargement of the lengths by a logarithm is used.

For a spatial version use the [two-current kernel](../signed-drift/kernel.md).
With roots $0,x$, $A(x)$ is the probability of disconnection and $P_x$ is
the symmetrized displacement law of the two sinks given disconnection.
Write
$$
 H(x,y)=\sum_z\operatorname{Cov}(\sigma_0\sigma_x,\sigma_z\sigma_{z+y})
       =2s^2 A(x)P_x(y)=H(y,x),\qquad x,y\ne0.
$$
For some absolute $a>0$ put $m_x=\sum_w e^{a d(w)}P_x(w)$.
For each fixed $R\ge1$ and every family $u_x\ge0$ supported on
$0<d(x)\le R$,
$$
 \boxed{\quad
 \sum_{x,y} u_x u_y A(x)P_x(y)
 \ \ge\ \frac{c_R}{V}\left(\sum_x u_x A(x)m_x\right)^2 .
 \quad}                                                          \tag{2}
$$
In particular, setting $u$ equal to an indicator gives, for every nonempty
subset $D$ of that box,
$$
 \frac{\sum_{x\in D}A(x)P_x(D)}{\sum_{x\in D}A(x)}
 \ \ge\ c_R\frac{\sum_{x\in D}A(x)}{V}.
$$
For a singleton the stronger form reads $P_x(x)\ge c_R A(x)m_x^2/V$.
The set estimate concerns an average over starting points. It gives no
entrywise lower bound for a specified pair of distinct distant displacements.

## 2. Decay between half-spaces for nonlinear observables

Let $F,B$ be centered real local functions supported at heights $\le0$
and $\ge n$ along axis $i$, respectively. Then
$$
 |\langle FB\rangle|\le e^{-n/\xi_i}\|F\|_2\|B\|_2,\qquad n\ge0. \tag{3}
$$
Here is the extension of [Box (2)](../thermal-weight/box.md) needed for
products and centered energy sums. Write $\theta_t$ for reflection about
height $t$. Site and bond reflection positivity follow as in
[Planes §2](../fixed-ratios/planes.md), using conditioning on a plane
and the positive crossing matrix, respectively. They give
$$
 c_m=\langle F\theta_{m/2}F\rangle\ge0,\qquad
 c_m^2\le c_{m-1}c_{m+1}\quad(m\ge1).
$$
Indeed, at the plane $(m-1)/2$ test $F$ and its translate one step down.
For fixed $F$ expand in spin monomials and use centering to take
covariances. The absolute covariance of two disjoint monomials is at most
the sum of $G$ over cross pairs. To see this, add and subtract each
monomial from the sum of the spins on its support. Both resulting
functions are increasing. Add the FKG inequalities for like signs and
then for opposite signs. Each cross pair is bounded by
$e^{-m/\xi_i}$ by the axial bound in [Planes §2](../fixed-ratios/planes.md).
Thus $\limsup_m c_m^{1/m}\le e^{-1/\xi_i}$. Log convexity now gives
$c_m\le c_0 e^{-m/\xi_i}$, including the zero case by the same three-term
inequality. Use $c_0\le\|F\|_2^2$ and reflected Cauchy–Schwarz at $n/2$,
applying the diagonal estimate on both sides, to get (3).

One consequence is that projection of $F$ onto functions of any finite
set in the opposite half-space has $L^2$ norm at most
$e^{-n/\xi_i}\|F\|_2$. The projection is centered, so (3) applies to
the projection itself. This part allows products with no prescribed
parity on the far side.

## 3. A sum over three boxes

Tile the lattice by boxes $C_j$, $j\in\mathbb Z^3$, with sides
$\ell_i=\lceil L_i\rceil$, translating the box
$C_0=\prod_i\{0,\ldots,\ell_i-1\}$ by $(j_i\ell_i)_i$. Write
$N=|C_0|\le 8V$ and
$$
 Y_j=N^{-1/2}\sum_{z\in C_j}\sigma_z .
$$
Then $\|Y_j\|_2\le\sqrt s$ by the row sum and
$\|Y_j\|_6\le C\sqrt s$. Indeed GHS at nonnegative fields and spin flip
give $\langle e^{tY_j}\rangle\le e^{s t^2/2}$ by integrating the
second derivative of its log moment generating function from zero.
One can take finite free boxes first and pass to the limit.

Let $E_k$ be translates by the same tiling of any centered local $E_0$,
supported within distances $R L_i$ of $C_k$ in each coordinate.
Set $D=\max(\|j\|_\infty,\|k\|_\infty)$. We claim
$$
 |\langle Y_0Y_j E_k\rangle|
     \le C_R e^{-D/4}s\|E_0\|_2.                               \tag{4}
$$
Choose an axis attaining $D$. The ordered indices $0,j_i,k_i$ have
a gap at least $D/2$, separating one factor from the other two. Taking
the box sizes and support margins into account, the separation $n$
in lattice sites satisfies $n/\xi_i\ge D/2-1-2R$ when
$D/2>1+2R$. Otherwise ordinary Hölder suffices at a cost absorbed in
$C_R$.

If $E_k$ is isolated, apply (3) with the centered product $Y_0Y_j$,
whose centered $L^2$ norm is at most $Cs$. If one spin sum $Y$ is
isolated, call the other $Y'$. Let $Z$ be the conditional expectation
of $Y$ given the spins on the union of the supports of $Y'$ and $E_k$.
By (3) and conditional Jensen,
$$
 \|Z\|_2\le e^{-n/\xi_i}\sqrt s,\qquad
 \|Z\|_6\le C\sqrt s,\qquad
 \|Z\|_3\le\|Z\|_2^{1/2}\|Z\|_6^{1/2}.
$$
Apply Hölder with powers $3,6,2$ to $\langle ZY'E_k\rangle$. This proves
(4) even if the two nonisolated supports overlap. In particular no fourth
moment of the centered bond sum is needed. For example $b=1/16$ gives
$$
 \sum_{j,k}e^{b\|j\|_\infty}
       |\langle Y_0Y_j E_k\rangle|\le C_R s\|E_0\|_2 .          \tag{5}
$$
The number of pairs on shell $D$ is $O((1+D)^5)$.

## 4. Spatial estimate

Take $E_k=\sum_{z\in C_k,x}u_x(\sigma_z\sigma_{z+x}-G(x))$ in (5).
GKS makes every individual covariance in the expansion nonnegative.
Consequently
$$
 \|E_0\|_2^2\le N\sum_{x,y}u_xu_y H(x,y).
$$
In the expansion of the left side of (5), a spin pair at $v\in C_0$,
$v+w\in C_j$ satisfies $d(w)\le 2\|j\|_\infty+2$.
Replace the weight in (5) by $e^{b d(w)/2}$ at a constant cost, and
use translation invariance after summing over all $k,j$. The average
over $v\in C_0$ cancels the $1/N$ from the two spin sums. This gives
$$
 \sum_{w\ne0,x} e^{b d(w)/2} u_x H(x,w)
 \le C_R s\left(N\sum_{x,y}u_xu_y H(x,y)\right)^{1/2}.
$$
Inserting the identity for $H$ proves (2) with $a=b/2=1/32$ in its
statement. The constants depend on the fixed margin $R$ only.

## 5. Signed nearest-neighbour perturbations

Use the reflection-symmetric density
$$
 e_z=\sum_i h_i\left(\frac{\sigma_z(\sigma_{z+e_i}+\sigma_{z-e_i})}{2}
                          -G(e_i)\right),\qquad E_k=\sum_{z\in C_k}e_z .
$$
By translation invariance and the locally summable derivative series,
$$
 h\cdot\nabla\chi=\sum_{j,k}\langle Y_0Y_j E_k\rangle .
$$
The boxes are held fixed in this identity. Equation (5) thus bounds
$|h\cdot\nabla\log\chi|$ by $C\|E_0\|_2$.

We show $\|E_0\|_2^2\le C N h^\top\Gamma h$. For a rectangle with any
finite transverse section and length $l$ along $i$, let $c_k$ be the
covariance of the two sums of $e_z$ on congruent sections at distance
$k$, divided by the transverse area. Reflection symmetry of the density
and reflection positivity at the midpoint give $c_k\ge0$ for $k\ge2$.
For $k=2$ both supports may touch the reflecting site plane, allowed
by conditioning. The variance per site in the rectangle equals
$$
 c_0+2\sum_{k\ge1}(1-k/l)_+ c_k
 \le c_0+2\sum_{k\ge1} c_k+2|c_1|/l .
$$
The unweighted sum is the limit as the length goes to infinity. By
the two-product pair-covariance bound in [Currents §4](../fixed-ratios/current.md)
and Cauchy–Schwarz, $\sum_z|\langle e_0 e_z\rangle|
\le C|h|^2\sum_z G(z)^2$. In particular
$|c_1|\le C|h|^2\sqrt s$ by [Thermal §2](../fixed-ratios/thermal.md).
Since $\ell_i\ge c\sqrt s$ by the same reference, the error is at most
$C|h|^2$ for $l=\ell_i$, independently of the other two sides.
Apply this comparison in each coordinate, passing previous lengths to
infinity by absolute summability. The final variance per site is
$\sum_z\langle e_0 e_z\rangle=h^\top\Gamma h$.

To absorb the three errors, $h^\top\Gamma h\ge c|h|^2$. In a growing
cube take the sum of $e_z$ and condition on all odd sites. The even
spins are conditionally independent, with variances bounded below by
finite energy. Each interior even site $z$ has coefficient
$\sum_i h_i(\sigma_{z+e_i}+\sigma_{z-e_i})$. Every pattern of these
six neighbours has probability bounded below by finite energy, so the
expected square of the coefficient is at least $c|h|^2$.
Retain just these sites in the expected conditional variance, divide
by the volume and take the limit. This proves the absorption and (1).

## 6. Consequences for the reverse widths

Set $\mathcal A=\sum_i J_i A(e_i)$, $R_s(w)=\sum_i J_iP_w(e_i)$,
$T=\sum_{w\ne0}R_s(w)$ and
$L_s(w)=\sum_i J_i A(e_i)P_{e_i}(w)/\mathcal A$. The symbol $L_s(w)$
is a probability mass, distinct from a side length $L_i$.
Write $q=s\,db_J(s)/ds=1/(2s\mathcal A)$ for the inverse slope with
respect to $\log s$. Equation (2) with $u_{e_i}=J_i$ yields
$$
 V U' q^2
 =\frac{V}{2\mathcal A}\sum_i J_i L_s(e_i)
 \ \ge\ c\left(\sum_w e^{a d(w)}L_s(w)\right)^2\ge c .         \tag{6}
$$
Also, since $R_s(e_i)\ge J_iP_{e_i}(e_i)$, the singleton estimate and
[Domination §4](../thermal-weight/domination.md) give
$$
 \sum_i R_s(e_i)\ge c\,\mathcal A/V\ge c_J T/V.                 \tag{7}
$$
In fact, for every $i,j$ one has
$$
 P_{e_i}(e_j)\asymp R_s(e_i)\asymp L_s(e_i)
 \ \ge\ c_J\max\left\{\frac{T}{V},\,\frac1{s\sqrt V}\right\}.
$$
For the second lower bound, $s\sum_i J_iL_s(e_i)=qU'$ and
$(qU')^2\ge c U'/V\ge c_J/V$ by (6) and §5.

Here are details of the orientation comparison used to pass from sums
to individual terms. Both the derivatives $\partial_i\chi$ and the
derivatives $\partial_i G(e_j)$ at fixed $j$ are comparable over $i$.
Consequently all $A(e_i)$ are comparable, and all entries of the symmetric
$\Gamma$ are comparable. The displayed probability comparisons follow
from $H(e_i,e_j)=\Gamma_{ij}$ and the definitions.

To verify the derivative comparison in the full range of positive shapes,
work first in a finite free box. For two incident perpendicular bonds
$e=ox$, $f=oy$ in a complete elementary square, let $I_e,I_f$ be their
FK indicators and $p_b=1-e^{-2K_b}$ the bond parameters.
For any increasing bond function $F$ independent of the parameters,
[the finite comparison (2)](../proof.md) gives
$$
 \partial_{K_f}\langle F\rangle\ \ge\
 \frac{p_e}{p_f}\frac{\operatorname{Cov}(I_e,I_f)}
                       {\operatorname{Var}(I_e)}
        \partial_{K_e}\langle F\rangle .
$$
This conditioning identity and inequality hold at all positive couplings.
The covariance equals $p_ep_f/4$ times
$\operatorname{Cov}(\sigma_x,\sigma_y\mid\sigma_o=+)$ by the spin
coupling. Given this pin, condition further on spins outside the three
remaining vertices of the square. The remaining chain has bounded
fields and two couplings bounded above and away from zero. Its endpoint
covariance is uniformly positive. Indeed its unnormalized endpoint
weight matrix is a product of positive diagonal field matrices and the
two crossing matrices with entries $e^{K_b st}$ for $s,t=\pm1$.
The determinant is positive and bounded away from zero on this compact
parameter set, and the covariance is four times the determinant after
normalizing the matrix by its total mass. The covariance of the two
conditional means is nonnegative by monotonicity and FKG. This proves
the required uniform positive coefficient. Take for $F$ a connectivity
indicator or a sum of these, representing the correlation or susceptibility.
Sum over the origins of the two positive-axis bonds in complete squares
and exhaust. Contributions near the boundary vanish by the summable
derivative majorants of §1. Interchanging the directions gives the reverse
inequality.

For a signed refinement put
$n=\nabla\log\chi/(J\cdot\nabla\log\chi)$ and
$I=(n^\top\Gamma^{-1} n)^{-1}$. Positive definiteness was proved in §5.
Minimizing $h^\top\Gamma h$ under $n\cdot h=1$ gives $I$, and $J$ is
feasible. Equation (1) gives
$$
 c\le V I q^2\le V U' q^2 .                                    \tag{8}
$$
As an integrated consequence, for $\beta_1<\beta_2<\beta_c$ with
$s_j=\chi(\beta_j)\ge2$, Cauchy–Schwarz gives
$$
 \left(\log\frac{s_2}{s_1}\right)^2
 \le C V(s_2)(\beta_2-\beta_1)
            \int_{\beta_1}^{\beta_2} I\,d\beta
 \le C V(s_2)(\beta_2-\beta_1)[U(\beta_2)-U(\beta_1)] .         \tag{9}
$$
Here $V$ is nondecreasing by GKS. If the axial length and specific heat
powers exist, $\xi_i=t^{-\nu_i+o(1)}$, $U'=t^{-\alpha+o(1)}$ with
$t=\beta_c-\beta$, (1) implies $\sum_i\nu_i+\alpha\ge2$.
Otherwise $\sqrt{VU'}$ is integrable at $\beta_c$, contradicting
divergence of $\log\chi$. No susceptibility power is assumed.

Finally compare two shapes $A,B$ at each common $s$, with
$f_M(s)=s^2/(M^2+s^2)$ and $W_J=\int_1^\infty f_M q_J\,d\log s$.
Under $d\pi_A=f_M q_A\,d\log s/W_A$,
$$
 \boxed{\quad
 \pi_A\{s\ge2:\ q_A\sqrt{V_B I_B}\le z\}
       \le C_B z\, W_B/W_A\qquad(z>0). \quad}                    \tag{10}
$$
Indeed (8) gives $q_A\le C_B z q_B$ on this event. By
[Domination §4](../thermal-weight/domination.md) the right side can
also use $C_{A,B} z W_B^{\rm rev}/W_A^{\rm rev}$.
Thus a ratio $W_A^{\rm rev}/W_B^{\rm rev}\ge M^\delta$ forces
$V_B I_B q_A^2>M^{2(\delta-\epsilon)}$ outside $\pi_A$ mass
$O(M^{-\epsilon}+M^{-1})$ for $0<\epsilon<\delta$. The initial levels
cost $O(M^{-1})$ since $W_A\ge c_A/M$.

It would suffice to obtain mass at least $M^{-o(1)}$ in (10) with
$z=M^{o(1)}$ for both orders of the two shapes. Neither (6) nor (8)
provides that mass. In particular even the local lower estimate (7)
leaves open an excess of local returns over the correlation-volume
average by a power of $s$. The comparison of the logarithms of the
reverse widths to accuracy $o(\log M)$ is unresolved.
