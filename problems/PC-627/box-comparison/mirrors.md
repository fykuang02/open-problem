# Mixed spin responses under reflection in a coordinate plane

In the setting of [Mixed responses](../mixed-comparison/README.md) use
$G(x)=\langle\sigma_0\sigma_x\rangle$ and
$R(x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y)$, where
$e_0=\sum_i J_i \sigma_0(\sigma_{e_i}+\sigma_{-e_i})/2$.
The coefficients $J_i$ in this **local observable** are held fixed.
The three coupling strengths and the three coefficients need not
be equal. The argument also works if some observable coefficients
are zero.

## 1. A pointwise reflection inequality

Let $\theta$ reflect one coordinate through zero and let $x,y$ lie
in the same closed half-space of that plane, with $x$ off the plane.
Write $D(x,y)=G(x-y)-G(x-\theta y)$. Then
$$
 \boxed{\quad
 R(x,\theta y)-R(x,y)\ \ge\
 \frac{D(x,y)}{1-G(x-\theta x)} R(x,\theta x)\ \ge\ 0 .
 \quad}                                                         \tag{1}
$$
If $y$ is also off the plane the corresponding bound with $x,y$
interchanged holds simultaneously. In particular, for all $x,y$
(including sites on any coordinate planes)
$$
  R(|x|,|y|)\ \le\ R(x,y)\ \le\ R(|x|,-|y|),
  \qquad |x|=(|x_1|,|x_2|,|x_3|).                                \tag{2}
$$
This follows by making simultaneous sign changes and then reflecting
one coordinate of one site at a time. If a coordinate of the first
site is zero the corresponding inequality is equality by symmetry.

Here is a finite-volume proof of (1). Take a reflection-symmetric free box.
More generally consider any reflection-symmetric finite graph with a
fixed set $P$ of plane vertices and matching open halves $H,\theta H$.
Edges between the halves are absent except possibly $z,\theta z$.
Use ferromagnetic pair couplings and zero field. Increase the log
weight by $u E$ with $u\ge0$, where $E$ is any nonnegative linear
combination of the following spin observables:
* pairs with both ends in $P$,
* $\sigma_p(\sigma_z+\sigma_{\theta z})$, $p\in P$, $z\in H$,
* $\sigma_z\sigma_{\theta z}$, $z\in H$.

In particular $E=e_0$ is allowed on the lattice. Do not add a
single unpaired normal bond. This perturbation is local and
preserves the reflection symmetry.

Use the folding of [Folding §1](../signed-drift/folding.md), now
retaining all plane spins. Put $s_z=(\sigma_z+\sigma_{\theta z})/2$,
$t_z=(\sigma_z-\sigma_{\theta z})/2$ and
$S=\{z\in H:s_z\ne0\}$. Given $S$, the spins on $P\cup S$ and the
$t$ spins on $H\setminus S$ are two independent zero-field
ferromagnets. On $P\cup S$ the original plane edges are unchanged
and the $P$ to $S$ and within-$S$ couplings are doubled.
On $H\setminus S$ the within-half couplings are doubled.
An edge joining $z$ to its mirror contributes
$K_{z,\theta z}(2\mathbf1_{\{z\in S\}}-1)$ to the log weight.
In particular the conditional $t$ system has **no** dependence on $u$.

The weights of $S$ are proportional to the product of the two
partition functions and the exponential of those mirror-edge terms.
They are log-supermodular. Indeed one may extend each partition
function by independent zero-field spins at omitted vertices.
The extra factors of two have constant product. The active edge
vector at an intersection is the componentwise minimum, and at
a union it dominates the maximum. Apply GKS to the first and mixed
second derivatives of the log partition function, using that
complementing a subset also preserves log-supermodularity.
The mirror-edge terms are modular. Moreover the log derivative of
the weight in $u$ is increasing in $S$. For plane and incident
edges this follows from GKS in $P\cup S$, assigning value zero
to missing incident edges. For mirror edges it is immediate.
It follows by integrating this derivative and applying FKG to
the likelihood ratio that $S$ increases stochastically with $u$.
The argument is unchanged if $x\notin S$ is imposed for a fixed
$x\in H$, since this restriction preserves the lattice condition.

Denote perturbed expectations by brackets with subscript $u$.
For $x,y\in H$,
$$
 \frac{\langle\sigma_x(\sigma_y-\sigma_{\theta y})\rangle_u}
      {1-\langle\sigma_x\sigma_{\theta x}\rangle_u}
 =
 \mathbb E_u\left[
   \mathbf1_{\{y\notin S\}}
   \langle t_x t_y\rangle_{H\setminus S}
    \,\middle|\, x\notin S\right].
$$
Indeed the numerator is $2\langle t_x t_y\rangle_u$ by symmetry
and the denominator is twice the probability of disagreement at
$x$. The missing term on the right is assigned zero, and the
conditional function decreases in $S$ by GKS. The ratio is
nonnegative and nonincreasing in $u$. Its right derivative at zero
therefore gives (1) with the corresponding finite-volume
correlations and $E$ in the covariance, using GKS for the last
sign. If $y\in P$ the two differences are zero. For $x=y\in H$
the first inequality is equality. The denominator stays positive
by finite energy. Symmetric free exhaustion at fixed subcritical
couplings proves (1) without differentiating any infinite-volume
expectation.

### The reflected matrix and two-sided bounds

For the central observable $e_0$ write
$K_\theta(x,y)=R(x,\theta y)-R(x,y)$.
The matrix is positive semidefinite on every finite list of sites.
In fact this part holds for **any** simultaneous change of coordinate
signs $\theta$, and on arbitrary lists without a side restriction.
For real coefficients $c_x$ put
$Y=\sum_x c_x(\sigma_x-\sigma_{\theta x})$. Then
$\langle\sigma_0Y\rangle=0$ by reflection symmetry. For each central
bond $0b$, the signed-field inequality in
[Domination §1](../thermal-weight/domination.md), from
[Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2),
gives
$$
 \operatorname{Cov}(\sigma_0\sigma_b,Y^2)
 \le 2\langle\sigma_0Y\rangle\langle\sigma_bY\rangle=0 .
$$
Sum with the prescribed nonnegative weights and expand by simultaneous
sign symmetry to get $-2 c^\top K_\theta c\le0$. The matrix is
symmetric by that same symmetry. This proof also works on a symmetric
finite box. It uses the shared root zero, whereas the preceding finite
folding proof allows a broader class of observables.

For a single coordinate reflection and $x,y$ as in (1), put
$d_x=1-G(x-\theta x)$ and $H_\theta(x)=R(x,\theta x)$. Since
$R(x,x)=0$, (1) and the two by two principal minor give
$$
 0\le \frac{D(x,y)}{d_x}H_\theta(x)
 \le K_\theta(x,y)\le\sqrt{H_\theta(x)H_\theta(y)} .
$$
In particular if $D(x,y)>0$ then both sites are off the plane and
$$
 \left(\frac{D(x,y)}{d_x}\right)^2 H_\theta(x)
 \le H_\theta(y)
 \le \left(\frac{d_y}{D(x,y)}\right)^2 H_\theta(x).
$$
For example at neighboring sites lying strictly in the open
half-space the two diagonal responses are comparable with constants
uniform at large subcritical levels. Indeed the folding identity gives
$D(x,y)\ge 2\Pr(x,y\notin S)\tanh(2K_{xy})$ by retaining one edge,
and the probability is bounded below by finite energy. Across a
macroscopic gap these factors may deteriorate.

For full inversion write $H(x)=R(x,-x)$.
On the positive orthant (2) gives
$$
 0\le R(x,-y)-R(x,y)\le \sqrt{H(x)H(y)} .
$$
The upper estimate also controls the absolute value for arbitrary
$x,y$. We do not claim the first lower estimate with $D(x,y)$
for full inversion.

## 2. A consequence for a discrepancy between two shapes

At every level the sum of $R$ over the ordered pair of opposite
closed orthants $x_i\ge0,\ y_i\le0$ is between $m/64$ and $m$,
where $m=\sum_{x,y}R(x,y)$. Indeed each image under
$(x,y)\mapsto(|x|,-|y|)$ has at most 64 preimages. More strongly
the [fixed products](../mixed-comparison/rectangles.md) in a
hypothetical power discrepancy can always be chosen in these two
prescribed orthants. At the selection step use the first site
in the positive corner as in that proof. Map $y\mapsto-|y|$
in $E_t$. The lower bound on the central mass decreases by at most
eight by (2). All lower and upper absolute coordinate bounds are
preserved, the coordinate gaps increase or stay unchanged, and
the exclusions from $(x_i/2,2x_i)$ still hold. Use the original
argument on this smaller set, with the same dyadic partition.
This gives the full intervals and common boxes with all the same
powers, including the comparison to the weighted supremum at
the other shape. The removal of the aligned part then applies
as in [Contacts §5](../mixed-comparison/contacts.md).
The last step uses the separate upper bound on the aligned part.
We have not assumed reflection monotonicity of the transverse part
alone.

## 3. Two boxes of partners work for every first spin

Write $D(z)=\prod_i(1+|z_i|)$ from here on. On nonnegative sites
$x,u$ and nonpositive $v$ one has
$$
 D(u)D(v)R(u,v)\le
 \frac{2s}{G(x)}\big[D(u)R(x,-u)+D(v)R(x,v)\big].                 \tag{3}
$$
Indeed $R(a,b)/(G(a)G(b))$ is a squared Hilbert distance by
[Shells (2)](../width-ratios/shells.md), up to a common constant.
Insert $x$ in its triangle inequality, square and use
$(d_1+d_2)^2\le2d_1^2+2d_2^2$. Now
$R(x,u)\le R(x,-u)$ by (2), and $D(w)G(w)\le s$ by summing
over the rectangle between zero and $w$. In particular (3) has
**no restriction** on the scale of $x$.

Choose the common boxes $U,V$ as in §2 in a putative discrepancy,
with the parameters $\rho,\alpha,\nu,\kappa$ in
[Rectangles §1](../mixed-comparison/rectangles.md). Write $s_b=b^2$
for $b\in I_B$ and $L=\lceil\log M\rceil$.
At every such time and for **every** $x$ in the positive closed
orthant,
$$
 \boxed{\quad
 \max_{Y\in\{-U,V\}}\ \min_{y\in Y}
 \frac{D(y) R_B(b;x,y)}{G_{B,b}(x)}
 \ \ge\ c L^{-C} m_B(t)/s_b .
 \quad}                                                        \tag{4}
$$
Here $-U$ denotes the sign reversal of all its sites. In fact on
$U\times V$ the left side of (3) for $B$ is at least
$c L^{-C}m_B(t)$ by the mass conclusion of Rectangles and
$D(u)D(v)\ge |U||V|$, valid for these signed boxes. Minimize
separately in $u$ and $v$ on the right of (3), then keep the
larger minimum. The boxes are independent of $b,t,x$, though
the choice between the two can depend on all three.

The right side of (4) is greater than
$$
 M^\rho\sup_{\substack{a\in I_A,\ z\in\mathcal C_{A,a}\\
                       y_i\le0\ (1\le i\le3)}}
        \frac{D(y)R_A(a;z,y)}{G_{A,a}(z)},                      \tag{5}
$$
where $\mathcal C_{A,a}$ consists of all sites satisfying
$12\xi_{A,i}(a^2)\le z_i\le 13\xi_{A,i}(a^2)$.
Indeed $D(z)G_{A,a}(z)\gtrsim a^2$ throughout this corner by
[Profile (5)](../width-comparison/profile.md), and $z,y$ satisfy
the coordinate gaps in [Probes (4)](../mixed-comparison/probes.md).
Thus the supremum before multiplication by $M^\rho$ is at most
$C L^{12}\sup_{a\in I_A} m_A(a)/a^2$. By
[Persistent (6)](../mixed-comparison/persistent.md) this is
$O(L^{27/2} M^{\alpha-\kappa}m_B(t)/t^2)$, with all levels
asymptotic to $t^2$. The strict margin
$\rho+\alpha<\kappa$ gives the assertion.

In particular a single predetermined site of each partner box
suffices for the lower comparison when the first spin can be chosen
arbitrarily in the positive orthant. The reverse test may maximize
over its entire negative orthant. The test still needs a comparison
between models. A bound on the single reflected pair $R(x,-x)$
from below by the full scale has not been used.

## 4. A reflected diagonal or all 64 sign choices

There is a stronger alternative in a putative discrepancy. Keep the
parameters and the notation from Rectangles, in particular
$p=\max(\alpha,\nu)$ and $\rho+\alpha,\nu<\kappa<\lambda$.
After changing the absolute logarithmic losses, one of the following
two conclusions holds on a set of centers of original thermal
probability at least $c L^{-C}$, with at least
$c M^{\lambda-p}L^{-C}$ disjoint intervals as in that result.
The choice of alternative and boxes may depend on $M$, but they
are the same for all retained centers at that $M$.

* There is a box $U_*$ in the positive orthant at the correlation
  lengths of $B$ with side lengths at least $c\xi_{B,i}(t^2)L^{-C}$.
  The comparison holds on $U_*\times(-U_*)$, in particular on the
  single reflected pair $(x,-x)$ for any prescribed $x\in U_*$.
* There are positive boxes $U_*,V_*$, the first at the correlation
  lengths of $B$. The comparison holds on **all** products
  $\epsilon U_*\times\eta V_*$ for
  $\epsilon,\eta\in\{-1,1\}^3$ acting by coordinate signs.
  Each pair of absolute coordinate intervals is separated by at
  least $c\xi_{B,i}(t^2)$, and all six side lengths and distances
  from zero are at least $cM^\kappa L^{-C}$.

In each alternative write $\mathcal Q$ for the union of the stated
products and $N$ for the size of one product. The comparison means
$$
 \begin{split}
 N\min_{b\in I_B,\ z\in\mathcal Q} R_B(b;z)&\ge c L^{-C}m_B(t),\\
 \min_{b\in I_B,\ z\in\mathcal Q} R_B(b;z)
   &>M^\rho\max_{a\in I_A,\ z\in\mathcal Q} R_A(a;z).
 \end{split}                                                    \tag{6}
$$
The result for the one-sided intervals holds as well. At a fixed
$M$ this is an inclusive alternative.

**Proof.** Before mapping $y$ to $-|y|$ in §2 impose the additional
cuts
$$
 \big||y_i|-x_i\big|\ge c_0\xi_{B,i}(t^2)\quad(1\le i\le3).
$$
They retain positive mass for small fixed $c_0$. Indeed, write
$p_B=G_B/s$ and take $r_B$ from
[Domination (3)](../thermal-weight/domination.md) for the mixture.
The normalized pair law is bounded by
$p_B\otimes r_B+r_B\otimes p_B$. At each fixed site of the
$r_B$ factor two intervals of coordinate width $2c_0\xi_{B,i}$
cost at most $4c_0+O(1/\xi_{B,i})$ in the $p_B$ factor by the
plane bound. Then sum over the factors and axes. This argument
does not assume that $r_B$ itself has a diffuse marginal.

For each good center perform the selection of
[Rectangles §3](../mixed-comparison/rectangles.md) before its last
pigeonhole step, with these cuts. Use its coarse product $Q$
and finer $Q'=U\times(-V)$, where $U,V$ are positive.
Write $m=m_B(t)$, $\xi_i=\xi_{B,i}(t^2)$ and
$b_+=\max I_B$. As in that proof $|Q|\lesssim M^{30}$,
$|Q'|\gtrsim L^{-24}|Q|$, and
$$
 \min_{u\in U,\ v\in V}R_B(b_+;u,-v)\ge c L^{-18}m/|Q|.          \tag{7}
$$
The coarse side lengths are at most $C\xi_i/L$ on axis $i$.
Thus even after independent sign changes the coarse products
retain coordinate gaps at least $c_0\xi_i/2$ for large $M$.
They obey all the approximation hypotheses of Rectangles (2).
On **each** such coarse product, writing $\Delta P_J$ for the
nonnegative increment of the cross-product term across $I_J$,
$$
 \max \Delta P_B
 + M^\rho\max\big[R_A(\min I_A)+\Delta P_A\big]
    =o(L^{-D} m/|Q|)                                          \tag{8}
$$
for every fixed $D$. Indeed the total masses before multiplying
by $M^\rho$ are respectively at most $C m M^{\nu-\kappa}$ and
$C m M^{\alpha-\kappa}L^{3/2}$ by
[Persistent §2](../mixed-comparison/persistent.md).
The polynomial errors are harmless since $M^{-100}|Q|M^\rho$
is negligible. If every sign choice at $b_+$ has at least one
quarter of the corresponding value in (7), the second alternative
follows from (8) and the entrywise envelopes of Persistent.

Otherwise there exist $u\in U,v\in V$ and a coordinate sign change
$\theta$ with
$R_B(b_+;u,\theta(-v))< R_B(b_+;u,-v)/4$ by simultaneous symmetry.
At $b_+$ suppress the model and time. Put
$d(x,y)=\sqrt{R(x,y)/(G(x)G(y))}$. By its triangle inequality
and sign symmetry,
$$
 d(u,-v)\le d(u,\theta u)+d(u,\theta(-v))
            <d(u,-u)+\tfrac12 d(u,-v),
$$
where (2) bounds the first term. Consequently
$$
 R(u,-u)\ge \frac{G(u)}{4G(v)}R(u,-v),\qquad
 D(u)^2R(u,-u)\ge c D(u)D(v)R(u,-v).
$$
Indeed $D(v)G(v)\le b_+^2\asymp t^2$, while
$D(u)G(u)\ge c t^2$ by GKS from the central level, since the
first coarse box is inside $[11\xi_i,14\xi_i]$ on each axis.
Since $D(u)D(v)\ge|Q|$ and $D(u)\asymp \prod_i\xi_i=:V_0$,
(7) implies $R(u,-u)\ge c L^{-18}m/V_0^2$.

Let $Q_1$ be the first factor of $Q$ and take the new coarse
product $Q_1\times(-Q_1)$. Its size is at least $c V_0^2L^{-12}$
and at most $C V_0^2$. Estimate (8) holds there with this new
size, by the same argument. The maximum of $R_B(b_+)$ is at
least the preceding diagonal value. Subdivide each side of
$Q_1$ into $L^{48}$ equal integer parts up to rounding. For the
part $U_*$ containing $u$, the oscillation on
$U_*\times(-U_*)$ is at most
$C L^{-46}$ times the coarse maximum plus $C M^{-100}$ by
Rectangles (2). This maximum is at most $C L^{24}m/V_0^2$
by the same bound and $m_B(b_+)\le 2m$. Thus the oscillation
is $o(L^{-18}m/V_0^2)$ and (8) gives (6), using
$|U_*|^2\gtrsim V_0^2 L^{-300}$. The new sides have lengths
at least $c\xi_i L^{-50}$.

The two constructions use only a fixed power of $L$ possibilities.
Select a common alternative and product by the last pigeonhole
and spacing argument of Rectangles §3. All comparisons are on
finite sets and compact intervals with continuous response
functions. This proves (6). The same proof works on one-sided
intervals with $b_+=t$.

In the first alternative of (6) only **one** box of partners
is required in (4). Indeed for every $u\in U_*$ and every $x$
in the closed positive orthant,
$d(u,-u)\le d(u,x)+d(x,-u)\le 2d(x,-u)$ by (2).
At every $b\in I_B$ this gives
$$
 \frac{D(u)R_B(b;x,-u)}{G_{B,b}(x)}
 \ge \frac{D(u)^2 R_B(b;u,-u)}{4s_b}
 \ge c L^{-C}m_B(t)/s_b,
$$
using $D(u)G_{B,b}(u)\le s_b$ and $D(u)\ge |U_*|$.
