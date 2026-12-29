# A sixth cumulant and the thermal width

Keep the notation of [Field response](field.md), in particular
$D_4=D_{4,s}$ is the integrated **negative** fourth cumulant. Write
$\partial_i$ for the derivative varying every coupling on axis $i$,
$s_i=\partial_i s$ and $A_i=s_i/(2s^2)$. For a fixed bond $0,e_i$ put
$$
 K_{6,i}=\sum_{x_1,\ldots,x_4}
 \kappa(\sigma_0,\sigma_{e_i},\sigma_{x_1},\ldots,\sigma_{x_4}),
 \qquad
 Q_{6,i}=1-\frac{K_{6,i}}{8sD_4},
$$
where $\kappa$ is the joint zero-field cumulant. In particular
$8sD_4$ is the value of the same sum with coincident first two sites.
For the subcritical model at any fixed positive ratios,
$$
 \boxed{\qquad Q_{6,i}=\frac{\partial_i D_4}{8sD_4},\qquad
           c A_i^{5/2}\le Q_{6,i}\le1 .\qquad}                  \tag{1}
$$
Here $c>0$ is absolute. The nonnegative sign of $\partial_i D_4$
alone follows from [Camia, Jiang and Newman](https://arxiv.org/abs/2207.12247)
with the [corrected proof](https://arxiv.org/abs/2611.09151).
We derive the quantitative lower bound from an identity at positive
field. Section 4 gives a change of measure for the reverse width
that uses only fourth and sixth spin cumulants and the susceptibility.
It leaves open equality of width powers at different shapes.

## 1. Deleting a random component at positive field

Work first on a finite graph $V$ in zero or uniform field $h\ge0$.
Let $Z_V(h)$ be its spin partition sum with normalized counting measure,
$S=\sum_{x\in V}\sigma_x$, $m_{V,a}(h)=\langle\sigma_a\rangle_h$,
$s_V(a)=m'_{V,a}(0)$ and $D_{4,V}(a)=-m'''_{V,a}(0)$.
Extend the last three quantities by zero at deleted sites.
Primes on magnetizations denote field derivatives. Put
$$
 P_V(h)=Z_V(h)/Z_V(0),\qquad
 R_H(h)=P_H(h)^2/P_V(h)^2,\qquad
 L(C)=\langle S^2\rangle_{V,0}
        -\left\langle\left(\sum_{x\in H}\sigma_x\right)^2\right\rangle_{H,0}
 \quad(H=V\setminus C).
$$
Here $H$ carries the induced couplings. Thus $L(C)$ is the loss for
the spin **sum**, equal to $|V|^2$ times the loss for the average in
[Field response (2)](field.md). For each root $a$ let $\mu_a$ be the
following zero-field law. Draw $z$ with probability $G_V(a,z)/s_V(a)$,
take two independent currents with sources $az$ and $\varnothing$,
and let $C$ be the component of $a$ in their union. This is the
double-current law of [Curves §1](curves.md), including the
possibility $z=a$.

For distinct $a,b$ and $h\ge0$ we have
$$
 \begin{aligned}
 m'_{V,a}(h)&=s_V(a)\mathbb E_{\mu_a}R_H(h),\\
 \operatorname{Cov}_{V,h}(\sigma_a\sigma_b,S)
   &=s_V(a)\mathbb E_{\mu_a}\big[R_H(h)m_{H,b}(h)\big]
    +s_V(b)\mathbb E_{\mu_b}\big[R_H(h)m_{H,a}(h)\big].
 \end{aligned}                                                  \tag{2}
$$
In the second term $H$ is the complement of the component at $b$.

These are uniform real-field forms of the corrected identities of
Camia, Jiang and Newman, [Lemma 1 (8)–(9)](https://arxiv.org/pdf/2611.09151#page=2)
and [(15) with the symmetrization on page 5](https://arxiv.org/pdf/2611.09151#page=4).
For fixed root and sink the weight of a connected total of $m$ labelled
edge copies on $C$ includes $2^{m-|C|+1}$ admissible colourings, by
the rank of the incidence matrix over the two-element field. This gives
their weights after accounting for normalized spin counting measure.
Their identities extend to real fields by clearing finite partition
functions and analytic continuation. Sum over the second label in
the pair covariance, or the spin coupled to the bond, respectively.
We give a direct ghost-vertex proof to make the deletion conventions
explicit. Equations (3) and (7) are coefficient consequences. The
quantitative step is the comparison in (4)–(8) leading to the lower
bound in (1) and the width application.

To see this, add a ghost vertex $g$ with edge strength $h$ to every
site of $V$. The normalized zero-field partition sum of the augmented
graph is $Z_V(h)$ by spin flip. A spin product of odd degree in the
field has an extra label $g$ in the augmented zero-field moment.
Use the [two-colour switching rule](../layer-comparison/field-counts.md#31-two-colours)
and divide current weights by $Z_V(h)^2$.

* For $\operatorname{Cov}_{V,h}(\sigma_a,\sigma_z)$ start with
  sources $az,\varnothing$. Subtraction of the product of the means
  retains precisely $a$ disconnected from $g$, since switching $a,g$
  on their connection gives sources $zg,ag$. The component of $a$
  contains $z$ and has no ghost edge. Its exterior consists of two
  vacua on $H$ with the ghost. Compared with $\mu_a$, the exterior
  normalization changes by $R_H(h)$ after dividing by the new full
  normalization. Summing $z$ proves the first identity.
* For $\operatorname{Cov}_{V,h}(\sigma_a\sigma_b,\sigma_z)$ start with
  sources $abzg,\varnothing$. Subtracting the product retains $a,b$
  disconnected by switching $a,b$. Every component has an even number
  of labels, so the split is either $az\mid bg$ or $bz\mid ag$.
  In the first case the component at $a$ has no ghost edge. The
  exterior now carries sources $bg,\varnothing$, multiplying the
  exterior vacuum weight by $m_{H,b}(h)$. The reverse split gives
  the other term. This proves (2), also when $z$ equals a root.

Since $R_H(h)=1-h^2L(C)+O(h^4)$ on a finite graph,
$$
 \mathbb E_{\mu_a} L(C)=\frac{D_{4,V}(a)}{2s_V(a)}.              \tag{3}
$$
Replacing the double current in (3) by just its first colour would
change the deletion law and would invalidate this calculation.

## 2. Comparing a field derivative with its tangent

For every such deletion,
$$
 e^{-h^2 L(C)}\le R_H(h)\le1.                                   \tag{4}
$$
For the upper bound, Griffiths monotonicity gives
$\sum_H m_{H,x}(h)\le\sum_V m_{V,x}(h)$ after restoring the deleted
vertices and edges. Integrate in $h$. For the lower bound, (2), this
upper bound and $m_{H,b}(h)\le h s_H(b)$ by GHS show
$$
 0\le\partial_{K_{ab}}\langle S\rangle_{V,h}
       \le h\,\partial_{K_{ab}}\langle S^2\rangle_{V,0}.
$$
Here $K_{ab}$ varies a single edge. The right derivative in the
field of the second line of (2) at zero is exactly the zero-field
derivative with respect to that edge on the right. Integrate over
the restoration of all edges touching $C$, starting with its vertices
isolated. Each isolated spin contributes $\tanh h\le h$ and has unit
zero-field variance. Therefore
$\sum_V m_{V,x}(h)-\sum_H m_{H,x}(h)\le hL(C)$. Integration in $h$
gives the other side of (4). Restorations with an endpoint coupling
zero follow also by continuity of the finite spin formulas.

In particular, from the first identity of (2), (3) and (4),
$$
 m_{H,b}(h)\ge h s_H(b)-h^3 D_{4,H}(b)/6                         \tag{5}
$$
by applying the identities with $H$ as the full graph and integrating
$e^{-u}\ge1-u$. At any $b$,
$$
 0\le h s_H(b)-R_H(h)m_{H,b}(h)
 \le h^3\left[D_{4,H}(b)/6+s_H(b)L(C)\right].                   \tag{6}
$$
For this last bound split off $(1-R_H)m_{H,b}$ and use
$m_{H,b}\le h s_H(b)$. The bound is exact to third order at zero.

For example, on a transitive graph with bubble $B$ we now also have
$$
 \Pr_{\mu_a}\{L(C)\le u\,s^3/B\}\le e(1296u)^{1/3}\quad(u>0).
$$
Indeed take $h^2=B/(us^3)$ in (2), use (4) on the indicated event
and bound $m'(h)\le m(h)/h\le (1296B/h^2)^{1/3}$ by GHS and
[Field response (6)](field.md). Together with (3) and the fourth
cumulant bound this controls the lower tail on the scale of the mean.

## 3. From a bond to the integrated sixth cumulant

Take the cubic torus of side at least three with fixed positive
couplings by direction. Write $m(h)$ for the mean per site and
$B$ for the zero-field bubble. Choose $a=0,b=e_i$. Translation
invariance and reflection about the bond midpoint give
$$
 \partial_i m(h)=2s\,\mathbb E_{\mu_a}[R_H(h)m_{H,b}(h)].
$$
Indeed $\partial_i m$ sums the bond covariance with $S$ over one
orientation and divides by the volume, and the two terms of (2)
are now equal. Coefficients at zero give
$$
 s_i=2s\,\mathbb E_{\mu_a}s_H(b),\qquad
 \partial_i D_4=2s\,\mathbb E_{\mu_a}
       [D_{4,H}(b)+6s_H(b)L(C)].                               \tag{7}
$$
By negative fourth cumulant monotonicity, $0\le D_{4,H}(b)\le D_4$,
using isolation of deleted sites and restoration of their bonds.
Also $s_H(b)\le s$. Substitution of (3) gives $\partial_iD_4\le8sD_4$.

For the other bound, (6) and (7) give the first step below and
$m_{H,b}\le m(h)$ with the first identity in (2) gives the second,
$$
 1-\frac{h^2\partial_iD_4}{6s_i}
 \le \frac{\partial_i m(h)}{h s_i}
 \le \frac{m(h)m'(h)}{h s^2 A_i}
 \le \frac{1}{A_i}\left(\frac{1296 B}{h^2s^3}\right)^{2/3}.       \tag{8}
$$
Use $m'(h)\le m(h)/h$ and [Field response (6)](field.md) at the
last step. Take $h^2=1296(B/s^3)(2/A_i)^{3/2}$ so the last term
is $1/2$. Hence $\partial_i D_4\ge3s_i/h^2\ge c' s D_4 A_i^{5/2}$
by $D_4\le12s^4/B$. In (1) one may take $c=1/(41472\sqrt2)$.

The fourth field derivative at zero of
$\langle\sigma_a\sigma_b\rangle_h$ is $K_{6,i}-8sD_4$ by separating
the connected covariance and $m(h)^2$. On the other hand its first
field derivative is $\partial_i m(h)$, so the fourth derivative is
$-\partial_iD_4$. This proves (1) on the torus, and also explains
the coincident-site normalization since $\sigma_a^2=1$.

**Bulk limit.** Work on a compact positive subcritical coupling box
with subcritical upper corner. As in [Field response §3](field.md)
there is a common exponential bound for two-point functions in
periodic distance. Here is a direct way to dominate the sixth cumulant.
Among six labels of diameter $d>0$ split off one component of the
graph connecting labels at distances $<d/5$. This graph is disconnected
by the triangle inequality. A spin moment involving both groups differs
from the product of the two group moments by at most the sum of
two-point functions over cross pairs of labels. Indeed for even
total parity, the covariance retains a sector of the two currents
with all labels in the first and none in the second. In this sector
some component carries an odd number of labels of one group and
hence of both. Bound by the union over cross connections and switch
a connected pair into the vacuum colour. Its mass is bounded by the
pair correlation since the remaining spin moment is at most one.
For odd total parity the difference vanishes. This works also for
subsets and repeated labels.

In the finite moment formula for the cumulant replace each moment
by the product over the two groups, giving zero by independence.
The total change is bounded by $C e^{-c d}$ by the preceding estimate.
This is summable over the four free labels with a uniform tail.
The same reasoning applies to the fourth cumulant. Local convergence
by subcritical uniqueness thus passes the sums to the lattice.
Integrate the identity for $\partial_i D_4$ on a short coupling
segment and use bounded convergence, then differentiate using
continuity of the limiting sums. The first susceptibility derivatives
converge by [Curvature §3](../scale-control/curvature.md). This proves
(1) without taking a positive-field limit of the random components.

## 4. A fourth-cumulant measure for thermal widths

Along the ray $K=\beta J$ with fixed $J_i>0$ put
$$
 U(s)=\sum_i J_i Q_{6,i},\qquad D(s)=D_{4,s},\qquad
 d\nu_M(s)=\frac{Ms}{M^2+s^2}\,d\log D(s)\quad(s>1).
$$
This is a positive finite measure. Uniformly for $M\ge2$,
$$
 \boxed{\quad \nu_M((1,\infty))\asymp1,\qquad
 M W(M)=\frac18\int\frac{d\nu_M(s)}{U(s)},\qquad
 M W^{\rm rev}(M)\asymp_J\int\frac{d\nu_M(s)}{U(s)}. \quad}       \tag{9}
$$
Indeed $d\log D=8sU\,d\beta$ by (1), giving the identity for
$W=\int_0^{\beta_c}\chi^2/(M^2+\chi^2)\,d\beta$.
The reverse comparison follows from
[Domination §4](../thermal-weight/domination.md). To see the
normalization without a critical power, for $v\ge s\ge1$ use
$$
 1\le\frac{\mathcal B_v}{\mathcal B_s}\le(v/s)^2,\qquad
 \frac1{48}(v/s)^2\le\frac{D(v)}{D(s)}\le48(v/s)^4.
$$
The first two inequalities follow from Griffiths and Parseval
applied to the nonnegative decreasing normalized Fourier modes in
[Spectrum (1)](../thermal-weight/spectrum.md). The second pair
follows from [Field response (1)](field.md). Thus the logarithmic
increment of $D$ on every doubling interval is bounded and on
$[M,16M]$ it is bounded below by $\log(256/48)>0$. Summing over
dyadic intervals about $M$ gives the upper mass bound since the
weight decays geometrically on either side. Its positive minimum
on the displayed interval gives the lower bound.

For example, if $U(s)=s^{-\rho+o(1)}$ then
$MW^{\rm rev}(M)=M^{\rho+o(1)}$ with $0\le\rho\le1/2$.
Indeed $U$ is bounded above, and the interval $[M,16M]$ gives the
lower width power $\rho$, which cannot exceed $1/2$ by the
[unconditional width estimate](../scale-control/widths.md).
The matching upper bound follows from the same dyadic sum since
$\rho<1$. Thus a common power of this sixth-cumulant deficit
would suffice for a sublogarithmic difference of the log widths.
The measures $\nu_M$ depend on the shape. Neither the existence
of this power nor a comparison of its values across shapes has
been established here.

## 5. Finite regression

[check_field.py](check_field.py) also tests (2), (3), (7) and the
first two inequalities of (8). It sums the component mass of a
pair of currents by separating the component of a fixed root on
each induced graph. The direct spin calculation uses the covariance
of the bond with $S^2$ and with $S^4$, and with $S$ at seven positive
fields. On the prism and cube, the bond quantity tested in place of
the torus orientation derivative is the corresponding single-bond
covariance with the unnormalized spin sum. The two endpoints are
interchanged by a symmetry of the weighted graph. An independent recursion on labelled moments checks the sixth cumulant,
including coincident roots, and the explicit lower constant in (1) is
tested after squaring. The script does not test infinite-volume differentiability or the asymptotics of (9).

[The asymmetric graph test](check_asymmetric.py) separately evaluates each
term in the two-root identity without requiring a symmetry exchanging
the endpoints. It also sums the six labelled-site cumulant before
contracting the last four labels and checks the loss and real-field
bounds on all induced subgraphs. The examples include isolated sites.
All rational field exponentials are converted to bounds for the field
by a positive series with a geometric remainder bound.
