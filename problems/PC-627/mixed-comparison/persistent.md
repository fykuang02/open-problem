# A common set of distant spin pairs throughout two temperature intervals

Use the zero-field nearest-neighbour ferromagnet on $\mathbb Z^3$ with
fixed positive $J_i$, spins $\pm1$, and log weight
$\sum_{z,i}\beta J_i\sigma_z\sigma_{z+e_i}$. At the subcritical
susceptibility $s=t^2$ define
$$
 e_0=\tfrac12\sum_iJ_i\sigma_0(\sigma_{e_i}+\sigma_{-e_i}),\qquad
 R_J(t;x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y),\qquad
 F_J(t;w)=\sum_x R_J(t;x,x+w)=\partial_\beta G(w).
$$
Here $G$ is the spin two-point function at that temperature. Translation
invariance gives the last equality. For either array $X=R,F$ put
$$
 m_J(t)=\|X_J(t)\|_1=\chi'_J=2t^3g_J(t),\qquad
 g_J(t)=t\mathcal A_J(t^2),\qquad
 \mathcal A_J(s)=\chi'_J/(2s^2).
$$
All derivatives in these definitions vary $\beta$ before evaluating at
the specified level. By [Windows](../width-ratios/windows.md),
$c_J\le g_J(t)\le C_Jt$. Use the widths and the original probability
$$
 W_J=\int_1^\infty\frac{ds}{2(M^2+s^2)\mathcal A_J(s)},\qquad
 \pi_{J,M}(ds)=\frac{ds}{2W_J(M^2+s^2)\mathcal A_J(s)} .
$$
The reverse version $W_J^{\rm rev}$ replaces $\mathcal A_J$ by the
total return $T_J$ in that reference. The two widths are comparable.

A sum larger at every pair of temperatures need not, for arbitrary
arrays, be larger at any *fixed* spatial entry throughout the intervals.
We prove a stronger implication for these Ising arrays. Almost all the
larger response, measured at the central level, must sit on entries
that work simultaneously. At each such entry one can even maximize the
smaller response separately over temperature and position in a growing
neighbourhood. All volume factors below use counting measure.

## 1. A spatial envelope with a summable error

Write $R=P-U$ where $P$ is the sum of the two cross products of
two-point functions for each bond, with its weight in $e_0$, and $U$
is the corresponding sum of negative fourth spin cumulants. Both
$P,U$ are entrywise nondecreasing in $t$ by GKS and
[Camia, Jiang and Newman, corrected Theorem 1](https://arxiv.org/pdf/2611.09151#page=1).
This includes coincident sites. Pass from finite boxes to the limit at
each of the two temperatures being compared. Also $0\le R\le P$ and
$\sum P=2(\sum_iJ_i)t^4$. For $F$ sum all three arrays at fixed $y-x$
and keep the letters $P,U$ for their images. In either case on
$I=[a,b]$ one has
$$
 \begin{split}
 [X(b)-\Delta P]_+&\le X(u)\le X(a)+\Delta P\quad(u\in I),\\
 \Delta P&=P(b)-P(a),\qquad
 \|\Delta P\|_1=2(\sum_iJ_i)(b^4-a^4).
 \end{split}                                                     \tag{1}
$$
In particular for $t\in I$, with oscillation taken **separately at
every entry**,
$$
 \sum_z\operatorname{osc}_{I} X(\cdot;z)
 \le 2\|\Delta P\|_1 + m(a)-m(b).
 \tag{2}
$$
Indeed the oscillation is bounded by $\Delta P+\Delta U$. The same
estimate holds with total variation in place of oscillation. No sign
of the derivative of $R$ is assumed.

## 2. A power discrepancy forces simultaneous spatial comparisons

Suppose along a sequence that $W_A^{\rm rev}/W_B^{\rm rev}\ge M^\lambda$,
$\lambda>0$. Choose
$$
 \rho>0,\quad \alpha,\nu,\zeta\ge0,\qquad
 \max\{\rho+\alpha+\zeta,\nu\}<\kappa<\lambda .
$$
Let $s=t^2$ be drawn from $\pi_{A,M}$. Outside probability
$O(M^{\kappa-\lambda}+M^{-1})$ one has
$$
 t\le M^2,\qquad g_B(t)>M^\kappa g_A(t).
 \tag{3}
$$
Indeed $\mathbb E_{\pi_{A,M}}[g_A/g_B]=W_B/W_A$ and
$W_A\gtrsim M^{-1}$. The density in $t$ is bounded by
$C M t^2/(M^2+t^4)$, giving the tail estimate. In particular
$t\gtrsim M^\kappa$. At such a center put
$$
 I_A=t+[-1,1] M^\alpha g_A(t),\qquad
 I_B=t+[-1,1] M^\nu g_A(t).
$$
All levels on these intervals are asymptotic to $s$ after squaring.

Take $X=R$ on $\mathbb Z^6$ or $X=F$ on $\mathbb Z^3$. Allow any
nonnegative kernel $K(z,z')$ from entries of $A$ to entries of $B$
with $\sup_{z'}\sum_z K(z,z')\le M^\zeta$. It can be chosen after
seeing both arrays. Then, with $z$ sampled under $X_B(t)/m_B(t)$,
$$
 \boxed{\quad
 \inf_{b\in I_B} X_B(b;z)\ \ge\ \tfrac12 X_B(t;z)\
 > M^\rho\sum_{z'}K(z,z')\sup_{a\in I_A}X_A(a;z') .
 \quad}                                                         \tag{4}
$$
The conditional exceptional probability at each center satisfying (3)
is at most
$$
 C(1+\log M)^{3/2}
 \big[M^{\nu-\kappa}+M^{\rho+\alpha+\zeta-\kappa}\big].
 \tag{5}
$$
This holds for each choice of kernel. A sum of kernels fits the
same assertion with their combined column budget. There is no claim
that one exceptional set serves all possible kernels.

To prove it use the two-sided derivative bound
$|g'_J(t)|\lesssim (1+\log t)^{3/2}$ of [Shape (11)](shape.md).
For either interval, writing $h$ for its half length,
$|m(a)-m(b)|\lesssim t^3 h(1+\log M)^{3/2}$ for the endpoints,
by $g_J\lesssim t$. Therefore (2) gives
$$
 \sum_z\sup_{a\in I_A} X_A(a;z)
       \lesssim t^3 g_A(t) M^\alpha (1+\log M)^{3/2},\qquad
 \sum_z\operatorname{osc}_{I_B} X_B(\cdot;z)
       \lesssim t^3 g_A(t) M^\nu (1+\log M)^{3/2}.
 \tag{6}
$$
The mass where the first inequality of (4) fails is at most twice
the second sum in (6). The mass failing the strict inequality is at
most $2M^{\rho+\zeta}$ times the first sum. Divide by $m_B(t)$.
Continuity or monotone one-sided approximation makes the suprema
measurable.

There is also a version **independent of the new lower curvature
estimate**. Use $I_A=[t,t+M^\alpha g_A(t)]$ and
$I_B=[t-M^\nu g_A(t),t]$. From (1), the upper envelope for $A$
has sum at most $m_A(t)+\|\Delta P_A\|_1$. The lower envelope for
$B$ falls short of $X_B(t)$ by at most $\Delta P_B$. This proves
(4) with the same powers and **without** the logarithm in (5).

## 3. What the individual tests can require

Take $K$ to sum all translates in the coordinate cube of radius
$\lfloor M^\omega\rfloor$ in dimension $d=6$ or $3$. It fits the
budget with any $\zeta>d\omega$ at large $M$. For $R$ the same
ordered pair $(x,y)$ at $B$ therefore beats **every** pair
$(x+h,y+k)$ at $A$ with $\|h\|_\infty,\|k\|_\infty\le M^\omega$,
even their sum, for every pair of temperatures in (4).
One can simultaneously include averages on **all** integer coordinate
rectangles containing $z$ with side lengths at most $M^D$, for any
fixed $D>0$. Add to $K$ the convolution kernel
$$
 \mathbf1_{\{\|h\|_\infty\le M^D\}}
           \prod_{i=1}^d(1+|h_i|)^{-1}.
$$
Its column sum is $O_D((1+\log M)^d)$ and its weight dominates the
uniform weight on each such rectangle measured from $z$. A permutation
or a mass-preserving redistribution of the entries of $A$ can precede
the same tests. For example an axial dilation can spread each unit
cell uniformly over its dilated image and integrate onto the target
unit cells. The resulting columns sum to one, including the Jacobian.

These tests can use only very distant pairs at $B$. Fix $0<\theta<\kappa$
and let $\xi_i$ be the lengths of $B$ at **the center**, $V=\prod_i\xi_i$.
One can retain in (4) the pairs with
$$
 \min(\|x\|_\infty,\|y\|_\infty)\ge s^{1/4}M^{\theta/2},\qquad
 |x_i|,|y_i|\le 2\xi_i\log s,\qquad |y_i-x_i|\ge c_0\xi_i
 \quad(i=1,2,3).
 \tag{7}
$$
Their fraction of the central $R_B$ mass satisfying (4) is at least
$1-C c_0-o(1)$ for each small fixed $c_0>0$. Indeed $R_B\le C G(x)G(y)$,
$\sum_{\|x\|_\infty\le r}G(x)\lesssim(1+r)^2$, and
$p=G/s$ has exponential plane tails by
[Shells §3](../width-ratios/shells.md). The first two cuts thus cost
$O(M^{\theta-\kappa}+1/(t g_B(t)))$ relative to $m_B(t)$.
For the last cut use [Domination (3)](../thermal-weight/domination.md),
which bounds the joint probability by $p\otimes r+r\otimes p$ for a
probability $r$. Each strip costs at most twice the largest $p$-mass
in an interval of length $2c_0\xi_i$ along that axis, at most
$C(c_0+1/\xi_i)$ by [Planes (2)](../fixed-ratios/planes.md).
This also works for a mixture over the central bonds with the common
root zero. The choice $0<\omega<\kappa/6$ keeps all the translated
sites and separations distant on the original lattice for large $M$.

There are at least $c V$ **distinct displacements** satisfying both
(4) for $F$ and (4) for an individual pair in (7) for $R$, for small
fixed $c_0$. In fact the displacement law $L=F_B(t)/m_B(t)$ is the
image of $R_B(t)/m_B(t)$. Thus the intersection still has probability
bounded below. And $\|L\|_{3/2}\lesssim V^{-1/3}$ by the domination
just used, Young's inequality and
[Short (5)](../scale-control/short.md) for $p$. Hölder gives the count.
One may also impose $F_B(t;w)\ge c\,m_B(t)/(V\log^3 s)$ by decreasing
$c$, since the support allowed by (7) contains at most $C V\log^3 s$
displacements. These sites and displacements need not stay fixed as
the *center* varies.

## 4. A sufficient test with freely chosen local matches

For example take the one-sided intervals above and all the translations
with $\omega=\epsilon$ in dimension six. At a center $t$ measure the
fraction of $R_B(t)$ on pairs where some allowed shift and some pair
of temperatures give
$R_B(b;x,y)\le M^\epsilon R_A(a;x+h,y+k)$.
Set this fraction to one if an interval exits the domain $[1,\infty)$.
Use $\alpha=\nu=\epsilon$. If the mean fraction under $\pi_{A,M}$
is at least $M^{-\epsilon}$ for all large $M$ and arbitrarily small
$\epsilon>0$, for both orderings, then
$$
 \log(W_A^{\rm rev}/W_B^{\rm rev})=o(\log M).
$$
Indeed a contrary sequence admits $\lambda>0$ in one ordering.
Choose $\kappa=\lambda/2$, $\rho=\epsilon$, $\zeta=7\epsilon$ and
$10\epsilon<\kappa$. By (3)–(5) the mean is $o(M^{-\epsilon})$,
a contradiction. The implication also holds if the test counts only
matches at pairs in (7), with $\theta=\epsilon$ and fixed small
$c_0$, as a fraction of the full central mass. The estimate permits a different choice of
shift and temperatures at **each** pair.

The missing inequality is a lower bound for this fraction, or a
comparable two-shape input. We have excluded a discrepancy supported
only by spatial locations that move with temperature, by contacts, or
by too few displacements. A persistent discrepancy on a common set
of distant pairs has not been ruled out.
