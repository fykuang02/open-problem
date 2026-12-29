# Removing short distances from the energy bound

Consider the zero-field nearest-neighbour Ising ferromagnet on
$\mathbb Z^3$ with one term $\beta J_i\sigma_x\sigma_{x+e_i}$ per
undirected bond, $\sigma_x=\pm1$ and fixed $J_i>0$. Work at
$\beta=b_J(s)$ where the subcritical susceptibility equals $s$.
Use the axial exponential lengths $\xi_i$, and write
$$
 p(x)=\langle\sigma_0\sigma_x\rangle/s,\qquad
 V=\prod_i\xi_i,\qquad d(x)=\max_i |x_i|/\xi_i,\qquad
 v=\partial_\beta\log\chi=2s\mathcal A_J(s).
$$
Let
$$
 e_z=\frac12\sum_i J_i\sigma_z(\sigma_{z+e_i}+\sigma_{z-e_i}),\quad
 C(z)=\operatorname{Cov}(e_0,e_z),\quad
 R(x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y).
$$
Both covariances are nonnegative. All bounds below are for sufficiently
large $s$ and the constants may depend on the fixed shape. There are
no assumptions on critical powers or ratios of the three lengths.

## 1. Two estimates

The full heat response gives $v^2\lesssim V\sum_z C(z)$ by
[Information (1)](../width-comparison/information.md). The following
two bounds omit the contact term and every fixed neighbourhood. With
some $\delta>0$ and sufficiently small $c>0$,
$$
 \boxed{\quad v^2\lesssim V
 \sum_{c(v/s)^{1/(1+\delta)}\le d(z)\le1}
                 d(z)^{1+\delta/2} C(z).\quad}                   \tag{1}
$$
There is also a bound using the **actual lattice distance**. For
every fixed $0<a<2$,
$$
 \boxed{\quad v^2\lesssim_a V
 \sum_{\substack{\|z\|_\infty\ge c\sqrt v\\ d(z)\le1}}
             (\|z\|_\infty/\sqrt s)^a C(z).\quad}                 \tag{2}
$$
At $a=2$ the right side of (2) can be multiplied by $\log s$.
In particular the inner radius in (2) is at least a constant times
$s^{1/4}$. The two deletions are separate. The growing weight in
(2) above $\sqrt s$ is relevant for long axes.

The proof uses three products of spin sums with **both** sets in
each product on a common side of a coordinate plane. This strengthens
the same-side comparison in
[Energy §1](../width-ratios/energy.md) by removing the ratios of cube
and corner masses. Translating the central energy before reflecting
it gives sums of energy correlations over three-dimensional regions.
Section 5 reduces the mixed comparison to **two** products for any
pair of axes and gives a version of (1) outside a whole tube.
Section 6 gives a **single** product if the shared axis can depend
on the pair, and a lower bound for every first site in a prescribed
corner.

## 2. Three mixed responses

Take lengths $\ell_i\le\xi_i$ with $\ell_i>0$, write
$D(x)=\max_i |x_i|/\ell_i$, and take $0<r_0\le 1/2$. Assume
$$
 s\,p\{D<r_0\}\le c_0 v,\qquad r_0\min_i\ell_i\longrightarrow\infty
                                                               \tag{3}
$$
for sufficiently small $c_0$. For each cyclic permutation $(i,j,k)$
of $(1,2,3)$ put
$$
 \begin{aligned}
 U_i&=\{x:x_i\ge r_0\ell_i,\ x_j\ge0\},\\
 B_i&=\{y:4\le y_i/\xi_i\le5,\ -5\le y_j/\xi_j\le-4,\ |y_k|\le5\xi_k\},\\
 P_i&=s^{-1}R(U_i,B_i),\qquad R(U,B)=\sum_{x\in U,y\in B}R(x,y).
 \end{aligned}
$$
For finite sets $R(U,B)=\operatorname{Cov}(e_0,S_U S_B)$ with
$S_U=\sum_{x\in U}\sigma_x$. Interpret infinite sums by exhaustion.
We claim
$$
                     \sum_i P_i\asymp v.                        \tag{4}
$$
One may impose $d(x)\le2\log s$ on all three $U_i$ in (4).
The two spin sets in each product are separated by at least
$4\xi_j$ in direction $j$. Both are at height at least $r_0\ell_i$
in direction $i$.

We give the details of the lower bound because they also select the
sets to which reflection will be applied. By
[Shells (2)–(3)](../width-ratios/shells.md) and its proof,
$Q(x,y)=R(x,y)/(sv)$ is a probability with
$$
 Q(x,y)=\tfrac12 p(x)p(y)\|Y_x-Y_y\|^2,\qquad
 R(x,y)\le C_J s^2 p(x)p(y),\qquad v\gtrsim\sqrt s .            \tag{5}
$$
The vectors are centered under $p$ with mean squared norm one.
In particular $Q(I,I)\ge1/2$ on $I=\{D\ge r_0\}$ by (3). The
additional deletion $d>2\log s$ costs $O_J(1/(sv))$ by
[the plane tails](../layer-comparison/growth.md). Decrease $c_0$
so the lower bound still holds after this deletion.

For each sign vector $\epsilon$ use the corner
$K_\epsilon=\{4\le\epsilon_j x_j/\xi_j\le5\text{ for all }j\}$.
Its $p$-mass is bounded below by a positive constant, by
[Profile (5)](../width-comparison/profile.md). Write $y_\epsilon$
for the conditional $p$-mean of $Y$ there. Partition $I$ as follows,
breaking ties by index and giving zeros positive signs.

* On $d<1$ use the maximizing axis $i$ of $D$, the signs, and the
  dyadic shell $r\le D<2r$ with $r$ a power of two.
* On $d\ge1$ use the maximizing axis $i$ of $d$, the signs, and
  the integer shell $t\le d<t+1$, $t\ge1$.

For each sector $U$ pair it with the corner $K$ obtained by reversing
only sign $j$, the cyclic successor of $i$. The signed height on $U$
in direction $i$ is at least $r_0\ell_i$ in both cases. Also form
the twelve edges between corners differing in one sign.
For any fixed corner mean $y_*$,
$$
 Q(I,I)\le\sum_{x\in I}p(x)\|Y_x-y_*\|^2 .
$$
Join each $Y_x$ to the mean on its paired corner, then to $y_*$
along at most three corner edges. The squared distance is bounded by
four times the sum of squared increments. Jensen's inequality bounds
the first increments from $U$ by $2Q(U,K)/p(K)$ after summation
against $p$. An edge between $K,K'$ has squared increment at most
$2Q(K,K')/[p(K)p(K')]$, and carries at most unit starting mass.
Consequently
$$
 v\lesssim
 \sum_{U,K}\frac{R(U,K)}s+\sum_{K,K'}\frac{R(K,K')}s .          \tag{6}
$$
Reflect coordinate signs to put each sector into the positive
orthant. At each fixed choice of signs and $i$ the images are
disjoint as the shells vary, and their paired corners lie in $B_i$.
An edge changing sign $j$ also occurs inside one such product using
its cyclic predecessor $i$, after a sign reflection. All corners lie
inside the optional truncation for large $s$. Nonnegativity gives
the lower bound of (4) from (6). Each product is at most $sv$
before division by $s$, proving the upper bound.

## 3. Averaging the central energy before reflecting

We estimate the right side of (6), using untruncated sectors.
Assume by reflection that the shared direction is positive along $i$.
For a near sector at scale $r$ put
$m_j=\min(r\ell_j,\xi_j)$ for **each** $j$. For a far sector or
a corner edge put $m_j=\xi_j$ and choose a shared direction $i$
on an edge. Set
$$
 L=\prod_j m_j,\quad H=\{h:|h_j|\le m_j/16\ \forall j\},
 \quad n=\lfloor m_i/4\rfloor .
$$
All $m_j$ tend to infinity uniformly by (3) since nonempty near
shells have $r>r_0/2$. We have $|H|\asymp L$. Reflect by $\theta$
in the site plane $x_i=n$. Write $U,K$ for the pair, including
$U=K'$ for an edge, and $U^+=U+H$, $K^+=K+H$ for set sums.
The energies at $h\in H$ lie wholly on the near side. The enlarged
spin sets lie wholly on the far side since each original height
is at least $m_i$.

Let $\bar e$ be the average of $e_h$ over $H$. Translation invariance
and GKS give
$$
 R(U,K)=|H|^{-1}\sum_{h\in H}
      \operatorname{Cov}(e_h,S_{U+h}S_{K+h})
       \le\operatorname{Cov}(\bar e,S_{U^+}S_{K^+}).
$$
By reflected Cauchy–Schwarz on the centered variables,
$$
 R(U,K)^2\le
 2\operatorname{Cov}(\bar e,\theta\bar e)
     \langle S_{U^+}\theta S_{U^+}\rangle
     \langle S_{K^+}\theta S_{K^+}\rangle .                     \tag{7}
$$
Indeed, the Lebowitz fourth-moment bound cancels the pairing on
each side against the product of the means. The two remaining
pairings are the displayed product and
$\langle S_{U^+}\theta S_{K^+}\rangle^2$, bounded by that product
by reflection positivity. These coordinate reflections preserve
the interaction at every shape. The argument follows by conditioning
on the plane in symmetric boxes and taking the subcritical limit.

The reflected density at $h$ is $e_{\theta h}$ since the definition
uses both orientations. Each displacement $z=\theta h-h'$,
$h,h'\in H$, occurs at most $|H|$ times. It satisfies
$$
 m_i/4\le z_i\le 5m_i/8,\qquad |z_j|\le m_j/8\quad(j\ne i).
$$
Here the floor in $n$ costs at most two sites. For a near sector
$m_i=r\ell_i$ because the sector has $d<1$. Thus
$$
 \operatorname{Cov}(\bar e,\theta\bar e)\lesssim L^{-1}
 \begin{cases}
 E_r=\displaystyle\sum_{d(z)\le1,\ r/4\le D(z)\le r} C(z),
                                      &\text{near},\\
 E_*=\displaystyle\sum_{1/4\le d(z)\le1} C(z),
                                      &\text{far or edge}.
 \end{cases}                                                   \tag{8}
$$
All sums are over lattice sites.

The last spin factor in (7) is at most $C V s$ by the row sum.
For a near sector the first spin factor is at most
$\langle S_{U^+}^2\rangle\le C Ls\,p\{D\le5r\}$ since
$|x_j|\le 2m_j$ on $U$ and all differences in $U^+$ satisfy
$D\le5r$. For a far sector $|U^+|\le C(t+1)^3V$. The separation
from its reflection along $i$ is at least $(2t-5/8)\xi_i$, so
the plane tail gives the bound $C (t+1)^3 Vs e^{-2t}$ for that
factor. On an edge use $C Vs$. There are at most 24 sectors at
each shell. Substituting (7)–(8) in (6) and summing the exponential
tail gives
$$
 \boxed{\quad
 v\lesssim\sqrt V\left(\sqrt{E_*}
    +\sum_{r>r_0/2}\sqrt{p\{D\le5r\}\,E_r}\right).
 \quad}                                                        \tag{9}
$$
Only dyadic $r$ with a nonempty near sector need be retained.
The factor $L$ has canceled, even for very unequal side lengths.

## 4. Choosing the scales

Suppose $p\{D\le5r\}\le C r^b$ on the retained scales below one.
For $0<a<b$ use Cauchy–Schwarz in (9) with weights $r^a$ on
$E_r$. The other squared factor is at most a constant times
$\sum_{r<1}r^{b-a}+\sum_{r\ge1}r^{-a}$ on the dyadic grid.
Each site appears in at most three of the $E_r$. On $E_*$ we have
$D\ge d\ge1/4$. Thus
$$
 v^2\lesssim_a V\sum_{d(z)\le1,\ D(z)\ge r_0/8} D(z)^a C(z).   \tag{10}
$$
At $a=b$ the cost is $O(1+\log(1/r_0))$.

For (1) take $\ell_i=\xi_i$ and
$r_0=c_1(v/s)^{1/(1+\delta)}$. Use the
[uniform two-strip estimate](../width-comparison/uniform.md)
with its $\delta>0$. As $v\gtrsim\sqrt s$ and
$\min_i\xi_i\gtrsim\sqrt s$ by
[Planes (4)](../fixed-ratios/planes.md), all widths $r_0\xi_i$
tend to infinity. In particular the strip bound applies at $r_0$
and all retained scales up to a constant enlargement. This gives
$b=1+\delta$ and (3) by taking $c_1$ small, using also $v\lesssim s$.
Apply (10) with $a=1+\delta/2$.

For (2) take $\ell_i=c_2\sqrt s\le\xi_i$ and $r_0=c_3\sqrt{v/s}$
with small fixed constants. Then $r_0\ell_i\gtrsim s^{1/4}$. By
[the weak cubic mass bound](../thermal-weight/energy.md)
the $G$-mass of any $N$ sites is $O_J(N^{2/3})$. At $r_0$
and on the retained scales the number of sites in $D\le5r$
is $O(r^3s^{3/2})$, so (3) holds for small enough $c_3$ and
$b=2$. This proves (2), including the indicated endpoint cost.
Both choices in (4) admit a prescribed cutoff independent of $v$
by substituting a fixed lower bound $c_J\sqrt s$ for $v$ in $r_0$.

## 5. Two chosen axes

Choose any two distinct axes $i,j$ and write $k$ for the remaining
one. Set $d_{ij}(x)=\max(|x_i|/\xi_i,|x_j|/\xi_j)$. Define the
ordered products $P_{ij},P_{ji}$ by the definitions of $P_i$ in
§2, now using the indicated order in place of the cyclic convention.
In both products impose $d(x)\le 2\log s$ on the first spin.
For sufficiently small fixed $c_4>0$ we have
$$
                    P_{ij}+P_{ji}\asymp v                       \tag{11}
$$
with either of the following choices of height thresholds.

* Use $r_0\ell_l=c_4(v/s)^{1/(1+\delta)}\xi_l$ for $l=i,j$.
* Use $r_0\ell_l=c_4\sqrt{v/\log s}$ for $l=i,j$.

In the first case the two omitted strips intersect in a set of
$p$-mass at most $c_0 v/s$ by the uniform two-strip estimate.
For the second case the full row sum along **any** line parallel
to axis $k$ is $O_J(\log s)$. Indeed reduce to the central line
by coordinate monotonicity and integrate the Fourier transform
$\widehat G(p_i,p_j,0)\le\min(s,C_J/(p_i^2+p_j^2))$ by
[the infrared bound](../fixed-ratios/thermal.md). The number of
lines in the intersection is at most $C c_4^2 v/\log s$ for large
$s$, giving the same deletion estimate. Both height choices still
work with $v$ replaced by the lower bound $c_J\sqrt s$.

To prove (11), use $I$ consisting of the points inside the truncation
which reach the height threshold in absolute value along at least
one selected axis. It has $Q(I,I)\ge1/2$ by (5). Use just the four
corners specified by the signs in $i,j$, with $|x_k|\le5\xi_k$.
For each point choose an axis where the threshold is reached, keep
that sign and reverse the other selected sign to choose its corner.
Now at most two sign changes join any two corners. As in (6), every
resulting term appears after reflections in one of the two ordered
products with bounded multiplicity. This proves (11).

For the first choice there is also a directional energy bound
$$
 v^2\lesssim V\log s
 \sum_{\substack{d(z)\le1\\d_{ij}(z)\ge c(v/s)^{1/(1+\delta)}}}
              d_{ij}(z)^{1+\delta/2} C(z).                      \tag{12}
$$
Here is the change in the reflection argument. Use $D=d_{ij}$ for
both the near and far sectors in the truncated $I$, and use the
maximizing axis of $d_{ij}$. Take $m_l=r\xi_l$ for $l=i,j$ on
near shells and $m_l=\xi_l$ on far shells. Always take $m_k=\xi_k$.
The four enlarged corners have $O(V)$ sites. The bound on
$|U^+|$ now has one additional factor $O(\log s)$, from the
unrestricted transverse coordinate inside the truncation. On near
shells all differences still satisfy $d_{ij}\le5r$, and on far
shells the reflected separation along the selected axis is unchanged.
In (8) the near sum has $r/4\le d_{ij}(z)\le r,\ d(z)\le1$ and
the far sum has $d_{ij}(z)\ge1/4,\ d(z)\le1$. This gives (9)
with the additional factor $\sqrt{\log s}$ and the two-coordinate
distance. The same dyadic Cauchy–Schwarz estimate proves (12).
Thus none of the three individual thin axial tubes can supply all
of the required energy signal.

## 6. One product with a pointwise lower bound

Fix a choice of the height thresholds $h_l$ in §5 for all three axes,
taking the constant $c_4$ sufficiently small. Use a corner and a union
of regions, both prescribed at level $s$,
$$
 \begin{aligned}
 K&=\{x:8\xi_l\le x_l\le9\xi_l\text{ for every }l\},\\
 H&=\{y:d(y)\le2\log s,\ y_l\ge h_l\text{ for some }l,
                     \ y_j\le 6\xi_j\text{ for at least two }j\}.
 \end{aligned}
$$
Every pair in $K\times H$ has a shared positive axis above threshold
and separations of at least two axial lengths in two coordinates.
The axes can vary from pair to pair. For an absolute $c>0$,
$$
 \boxed{\quad
 \sum_{y\in H} R(x,y)\ \ge\ c\, v G(x)
      \quad\text{for every }x\in\mathbb Z^3,\qquad
 s^{-1}\operatorname{Cov}(e_0,S_K S_H)\asymp_J v .
 \quad}                                                        \tag{13}
$$
Here $G(x)=s p(x)$. In particular the row lower bound is
$c_J sv/V$ throughout $K$, by [Profile (5)](../width-comparison/profile.md).

Write $q$ for the marginal of $Q$ in (5). The centered vectors give
$q=(p+w)/2$ where $w(y)=p(y)\|Y_y\|^2$ is a probability.
All three laws are invariant under coordinate sign changes by
the definition of $e_0$, and $w\le2q\lesssim_J (s/v)p$ by (5).
Conditional on the absolute coordinates one may add three independent
uniform signs, including at zeros. Let $T$ be the region where
$|y_l|<h_l$ for every $l$. By the two-strip or line estimate in §5,
$w(T)\le1/100$ and $p(T)\le1/100$ for small enough $c_4$.
Also $w\{d>2\log s\}=o(1)$ by the plane tails.

Under $p$ each individual failure $|y_l|<h_l$ has probability at
most $(2h_l+1)/\xi_l$ by the plane
maximum. All three probabilities can be made less than $1/100$
for large $s$ by decreasing $c_4$, since $v\lesssim_J s$.
When all three absolute coordinates reach their thresholds, some
sign is positive with probability $7/8$. Deleting $d>6$ costs at
most $6e^{-6}$, so $p(H)>4/5$.

Under $w$ retain $d\le2\log s$ and $T^c$. If exactly one absolute
coordinate reaches threshold, its positive sign suffices. If two
reach it, giving them opposite signs suffices. In either case the
remaining coordinates below threshold are at most $6\xi_j$.
If all three reach threshold, exactly one positive sign suffices.
The conditional probability is thus at least $3/8$ in all cases,
and $w(H)>1/3$ for large $s$. It follows that
$$
 Q(H,H)\ge 1-2q(H^c)=p(H)+w(H)-1> 2/15 .
$$
For any $x$, expanding the squared distances around the conditional
$p$-mean on $H$ gives
$$
 \sum_{y\in H}p(y)\|Y_x-Y_y\|^2\ge Q(H,H)/p(H).
$$
Equation (5) proves the row estimate in (13), for example with
$c=1/15$. Sum over $x\in K$ and use $p(K)\gtrsim_J1$ and
$Q(K,H)\le1$ for the product estimate.

**A finite choice with separation in every coordinate.** For
$1\le l\le 60$ put $a_l=4l+4$ and replace $K$ by the corner $K_l$
with all coordinates in $[a_l\xi_j,(a_l+1)\xi_j]$. Use $H_l$
defined by removing from $H$ the points whose $j$th coordinate lies
in $[(a_l-1)\xi_j,(a_l+2)\xi_j]$ for some $j$. Each point is
deleted at most three times because the intervals along one axis
are disjoint. The total loss $\sum_l [Q(H,H)-Q(H_l,H_l)]$
is at most six by a union bound on the two sites. Thus some $l$
satisfies $Q(H_l,H_l)>1/30$, and (13) holds with $K_l,H_l$ and
$c=1/60$ at that level. All 60 corner masses have a common positive
lower bound by the same profile estimate with a fixed large cutoff.
The selected index may depend on the level.

**Number of partners.** For either product in (13), including the
selected version, let $E\subseteq\mathbb Z^3\times\mathbb Z^3$ be
any set of exceptions of $Q$-mass at most $\eta$. Except on first
sites of $p$-mass at most $2\eta/c$ we have
$$
 \sum_{y\in H:\,(x,y)\notin E}Q(x,y)\ \ge\ (c/2)p(x).
$$
Indeed remove the rows with $Q(\{x\}\times E_x)>(c/2)p(x)$,
where $E_x=\{y:(x,y)\in E\}$. The remaining rows have
$\sum_{y\in H\setminus E_x}G(y)\gtrsim_J v$ by (5). Hence
$$
 |H\setminus E_x|\gtrsim_J
       \max\{v^{3/2},\ V(v/s)^{1/\sigma}\}
 \qquad\text{for some }\sigma>1/3 .                            \tag{14}
$$
The first bound is the weak cubic estimate, the second is
$p(B)\lesssim_J (|B|/V)^\sigma$ from
[Four transitions §2](../width-comparison/four.md).
Inside the specified corner the number of exceptional first sites
is at most $C_J\eta V$, since $p(x)\gtrsim_J1/V$ there.
Thus if $\eta=o(1)$, at least $c_J V$ distinct first sites each
have the stated number of partners. All these bounds apply with
$H_l,K_l$ in the selected version.

## 7. Implications for a width discrepancy

Define a quantity using only the two-point row and energy correlations,
$$
 Z_J(s)=V(s)\sum_{d(z)\le1} d(z)^{1+\delta/2} C(z).
$$
For example, if $Z_J(s)\le s^{2h+o(1)}$ with $0<h\le1$ then
$v_J(s)\le s^{h+o(1)}$ and $W_J^{\rm rev}(M)\ge M^{-h-o(1)}$
by integrating $d\beta=ds/(sv)$ on $[M,2M]$ and using
[Domination §4](../thermal-weight/domination.md). This gives
$\underline\gamma_J\ge1/h$. An explicit sufficient input is
$V=s^{q+o(1)}$ and
$$
 \sum_{u/2\le d(z)\le u} C(z)
       \le s^{2h-q+o(1)} u^{-b}
 \quad\text{uniformly for dyadic }0<u\le1,\qquad b<1+\delta/2 .
$$
The bound only needs to hold down to the first annulus meeting
the cutoff in (1) to imply the same width conclusion directly.

Now suppose $W_A^{\rm rev}/W_B^{\rm rev}\ge M^\lambda$ on a sequence.
For $0<\rho<\lambda$ choose $0<\epsilon<\min(\rho,\lambda-\rho)$.
By [Windows (6)](../width-ratios/windows.md), except on original
thermal probability $O(M^{\epsilon+\rho-\lambda})$ for shape $A$,
the levels $u=(\sqrt s+x)^2$, $t=(\sqrt s+y)^2$ satisfy
$v_B(t)/t>M^\rho v_A(u)/u$ simultaneously for
$0\le x,y\le M^\epsilon$. Also $\sqrt s\gtrsim M^\rho$
by using zero offsets, so the levels are uniformly comparable.
In particular (1) forces
$$
 V_B(t)\sum_{c[M^\rho v_A(u)/u]^{1/(1+\delta)}\le d_B(z)\le1}
        d_B(z)^{1+\delta/2} C_B(z)
      \ \gtrsim\ M^{2\rho} v_A(u)^2 .                           \tag{15}
$$
All spatial quantities on the left are evaluated at $t$. Independently,
(2) gives the same lower bound for its weighted sum times $V_B(t)$
with the physical cutoff $c M^{\rho/2}\sqrt{v_A(u)}$.
By (13) the discrepancy itself is detectable by one finite
product at each level. In (15) one may replace $d_B$
in the lower cutoff and the weight by any $d_{B,ij}$ if the
left side is also multiplied by $\log t$, by (12).

For a stronger choice of levels use
[the two-sided derivative bound and its consequence (12)](shape.md).
With $\kappa=\max(\rho+\alpha,\nu)<\lambda$ and $\alpha,\nu\ge0$
one can take
$$
 |x|\le M^\alpha v_A(s)/(2\sqrt s),\qquad
 |y|\le M^\nu v_A(s)/(2\sqrt s)
$$
in (15), at exceptional probability
$O(M^{\kappa-\lambda}(1+\log M)^2)$. Indeed these endpoints use
$g_A(\sqrt s)=v_A(s)/(2\sqrt s)$, and the proof there gives
$u/s,t/s\to1$ uniformly on the event. Only the fixed shapes are
needed here.

For the individual pairs take the exceptional set of
[Persistent (4)–(5)](persistent.md) for $X=R$ at shape $B$ and
use the parameters and intervals of that result. At a center
satisfying its (3), $\eta=o(1)$ in (14). One can therefore retain
at least $c_B V_B v_B(s)^{3/2}$ distinct ordered pairs with the
simultaneous comparisons of that result, the shared axis of §6,
and mutual separation by a full length in each direction. The
corner index, lengths, height cutoffs and all retained pairs are
selected at the central level of $B$ and held fixed. Only the response
comparisons are asserted throughout the indicated temperature intervals.

The direction of (1) is important. It supplies no bound on
$Z_A/v_A^2$ from above. Even equality of the powers of $Z_A$ and
$Z_B$ would therefore leave room for unequal widths. A comparison
excluding (15) for arbitrary fixed shapes, and hence the general
vanishing of the signed average, is open.

## 8. Finite checks

Run [check_spatial.py](check_spatial.py) with Python 3.10 or newer.
It sums the spins on a periodic $24\times2\times2$ graph by an
integer transfer matrix, keeping the joint moments of up to six
observables and taking exact rational ratios. It checks the centered
reflection bound, the two cross pairings in (7), and the reflected
energy multiplicities in (8) at two choices of unequal couplings.
The geometric checks use different side lengths, including cases
where only some transverse widths are clipped. They also enumerate
the sign patterns in §6 and check the constants for the selection
among 60 corners. These tests do not verify infinite-volume
estimates or critical powers.
