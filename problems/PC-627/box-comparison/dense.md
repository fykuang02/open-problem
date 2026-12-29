# Dense separation in boxes with sides on the scale of a correlation length

Consider the subcritical cubic Ising model at two fixed positive
coupling ratios, in the notation of [Persistent](../mixed-comparison/persistent.md)
and [Contacts](../mixed-comparison/contacts.md). At level $s=t^2$
write $m=m_B(t)=2t^3g_B(t)$ and $\xi_i=\xi_{B,i}(s)$, and let
$V=\prod_i\xi_i$. Put $L=\lceil\log M\rceil$,
$D(x)=\prod_i(1+|x_i|)$ and let $\mathscr D$ consist of all pairs
$(x,y)$ with $|x_i-y_i|\ge\max(|x_i|,|y_i|)/3$ on each axis.
Assume on a sequence
$$
 W_A^{\rm rev}(M)/W_B^{\rm rev}(M)\ge M^\lambda,\quad
 \rho>0,\quad \alpha,\nu\ge0,\quad
 \max(\rho+\alpha,\nu)<\kappa<\lambda .
$$
Fix $0<\eta<1/2$. At center $t$ use the intervals
$I_A=t+[-1,1]M^\alpha g_A(t)$, $I_B=t+[-1,1]M^\nu g_A(t)$.
Define
$$
 \mathcal E_t=
 \left\{(x,y)\in\mathscr D:
 \min_{b\in I_B}D(x)D(y)R_B^\perp(b;x,y)
 > M^\rho\sup_{a\in I_A,\,(z,w)\in\mathscr D}
                         D(z)D(w)R_A(a;z,w)\right\}.
$$
In this note the two letters $A,B$ label the models. The estimates
are for sufficiently large $M$ on the sequence. Constants may depend
on the shapes, the exponents and $\eta$.

## 1. Two fixed choices for every first spin

There are three fixed lattice boxes $U,N,W$ and a set $T$ of centers
of **original** $\pi_{A,M}$ probability at least $cL^{-4}$. The
following properties hold at every $t\in T$.

1. The complete corner $K=\prod_i[12\xi_i,13\xi_i]\cap\mathbb Z^3$
   contains $U$. The opposite corner
   $\prod_i[-2\xi_i,-\xi_i]\cap\mathbb Z^3$ contains $N$.
   Both boxes have sides $\asymp\xi_i$. Each side of $W$ has
   $\gtrsim \xi_i g_B(t)/t\gtrsim M^\kappa$ sites.
   Its distance from zero is comparable to its length along each
   axis. Both $K\times N$ and $K\times W$ lie in $\mathscr D$,
   with coordinate separations $\gtrsim\xi_i$.
2. For **every** $x\in K$, one can choose $Z=N$ or $Z=W$ such that
   at least $(1-\eta)|Z|$ sites $y\in Z$ satisfy $(x,y)\in\mathcal E_t$.
   The same $y$ work throughout both temperature intervals.
   There is also **one fixed choice** $Z_*\in\{N,W\}$, common
   to all centers, with this property for at least $(1-\eta)|U|$
   choices of $x\in U$ at each center.
3. If the choice $W$ alone fails for even one $x\in K$, every side
   of $W$ has $\gtrsim \xi_i/L^{16}$ sites and every coordinate of
   $W$ is $O(\xi_i\log L)$ in absolute value. Thus a partner
   concentrated on smaller scales forces a single box to work
   throughout the whole first corner.
4. At least $c M^{\lambda-\max(\alpha,\nu)}L^{-5}$ centers in $T$
   have pairwise disjoint unions $I_A\cup I_B$.

The boxes are fixed for one $M$. The qualifying pairs in part 2 can
vary between centers. For any fixed $r$ choose $0<\eta<1/(4r)$.
Any $r$ centers in $T$ then share at least $(1-2r\eta)|U||Z_*|$
qualifying pairs by the union bound. A second consequence, using
the disjoint family in part 4, is that a fraction at least
$1-\sqrt{2\eta}$ of the pairs qualifies at a fraction at least
$1-\sqrt{2\eta}$ of its centers. The same statement holds for
$\pi_{A,M}$ conditioned on $T$. These conclusions use counting
measure on the boxes, with no weighting by response or by spin
correlation.

In comparison with [Rectangles](../mixed-comparison/rectangles.md)
one gains relative side lengths for $U,N$ without powers of $\log M$, near-full
counting density and an alternative that covers every first site.
The former all-sites minimum on the smaller box remains useful.
Here we allow an exceptional fraction of sites. The proof also gives
the unweighted comparison against the maximum of $R_A$ on the
whole corresponding product $U\times Z_*$ for qualifying pairs
constructed there, by a strict power margin and comparability of
the weights. For $x\in K$ one can similarly maximize on $K\times Z$.

## 2. Propagating a maximum to almost all of a box

We give the interpolation step explicitly. Let $0<\delta<1$ be fixed.
Let $h\ge32$ be a sufficiently large power of two depending only on
$\delta,\eta$. Partition each signed dyadic coordinate range with
$2^j\le |u|<2^{j+1}$ into $h$ equal consecutive integer intervals
for $2^j\ge h$. Only these large ranges are used. Suppose the
variable coordinates of a product $P$ of $d\le6$ such intervals
have lengths in sites at least $M^\kappa/C$, and throughout the
product $|x_i-y_i|\ge\max(|x_i|,|y_i|)/3$. Either all six coordinates
vary or $x$ is held fixed and just the three coordinates of $y$
vary. For $f=R_B(t;\cdot)$, set $H=\max_P f$. Then
$$
 H\ge M^{-40}\quad\Longrightarrow\quad
 |\{z\in P:f(z)< M^{-\delta}H\}|\le \eta^2 |P|.
 \tag{1}
$$
The value $1/3$ in the separation condition can be reduced to $1/4$
without changing the conclusion.

Indeed, on a line of length $n$ sites the distance to each of
$0,1,-1$ and the corresponding coordinate of the other label is
at least $hn/5$ for large $M$. The transfer matrix proof of
[Rectangles §2](../mixed-comparison/rectangles.md) extends that
coordinate to a complex disk of radius $hn/10$ about the midpoint.
The changing gaps have positive real part on the disk. The bound on
the norm of the complex powers of the normalized transfer matrix
gives an absolute approximation error at most $C(5/h)^{k+1}$
on the integer line for a polynomial of degree $k$. As in that proof,
one may take coefficient limits for each line in the infinite-volume
limit. Choose $k=\lceil 120\log M/\log(h/5)\rceil$. The error is
at most $M^{-100}$.

Here is a one-dimensional interpolation estimate. If a set $S$ of at
least $\theta n$ sites satisfies $f\le u$ and $\theta n\ge 2(k+1)$,
choose $k+1$ sites in increasing order using the first site and then
every $\lfloor |S|/(k+1)\rfloor$-th site of $S$. Consecutive sites
are at least $\theta n/(4k)$ apart, for $k\ge1$. In the Lagrange
formula on the line each basis polynomial in position $j$, numbered
from zero, has absolute value at most
$(4k/\theta)^k/[j!(k-j)!]$. The sum is at most $(8e/\theta)^k$
using $k!\ge (k/e)^k$. Thus
$$
 \max f\ \le\ (8e/\theta)^k (u+M^{-100})+M^{-100}.
 \tag{2}
$$
Use $\theta=\eta^2/6$. If a subset of a product has density
greater than $\eta^2$ and $f\le u$ there, fill all first-coordinate
fibers having at least a $\theta$ fraction in the set, using (2).
On the product of remaining coordinates the set of filled fibers
has density greater than $\eta^2-\theta$, since the discarded
fibers cost at most $\theta$ overall. Repeat on the next coordinate,
retaining the bound uniformly over the already filled coordinates.
In dimension one the retained fraction exceeds $\theta$ or is at
least $\theta$, so the last application fills the product. Taking
$h$ large enough to give $(8e/\theta)^{6k}\le M^{\delta/2}$
eventually, the resulting bound with $u=M^{-\delta}H$ contradicts
$H\ge M^{-40}$. This proves (1).

## 3. A fixed auxiliary corner and the second box

Use the centers with $t\le M^2$ and $g_B(t)>M^\kappa g_A(t)$,
whose probability tends to one by
[Persistent (3)](../mixed-comparison/persistent.md). Then
$t\gtrsim M^\kappa$ and $ct\le \xi_i\le t^2$.
Write $p=G_B/s$, $Q=R_B(t)/m$, and use the centered Hilbert
representation of [Shells (2)](../width-ratios/shells.md),
$$
 Q(x,y)=\tfrac12p(x)p(y)\|Y_x-Y_y\|^2,\qquad
 Q_1=(p+r)/2,\qquad r(y)=p(y)\|Y_y\|^2 .
$$
The probability $r$ shares the coordinate sign symmetries of $p$,
and $Q(x,y)\lesssim (t/g_B(t))p(x)p(y)$.

Take $U$ and $N$ to be the products of the members of the preceding
dyadic partition containing $\lfloor12.5\xi_i\rfloor$ and
$-\lfloor1.5\xi_i\rfloor$, respectively. They have the required
locations and sizes. Throughout $K$ and $N$, one has
$p(x)\asymp 1/V$ by
[Profile (4)–(5)](../width-comparison/profile.md), so $p(N)\gtrsim1$.
The following set $H_0$ is independent of the first site. Require on
all axes
$$
 y_i\notin [5\xi_i,28\xi_i],\qquad
 c_0(g_B(t)/t)\xi_i\le |y_i|\le 2\xi_i\log s .
$$
Before the absolute cuts the set has $r$-mass at least $1/8$
because it contains the closed negative orthant. Its $p$-mass
is at least $1-6e^{-5}$ by the plane tails in
[Growth (G2)](../layer-comparison/growth.md), also for the closed
lower endpoint by taking a limit from below. Hence the mass of
its square under $Q$ is at least $1/8-6e^{-5}$ by the union bound.
The additional cuts cost at most
$C(c_0+1/g_B(t)+(t/g_B(t))s^{-2})$ by the product bound and the
plane maximum $1/\xi_i$. Take $c_0$ sufficiently small. This gives
$Q(H_0,H_0)\gtrsim1$.

Conditional variance on $H_0$ gives
$Q(\{z\},H_0)\ge p(z)Q(H_0,H_0)/(2p(H_0))$ for every $z$,
as in [Probes (2)](../mixed-comparison/probes.md). Summing over
$N$ gives $Q(N,H_0)\gtrsim1$. Only $O_h(L^3)$ three-coordinate
boxes meet $H_0$. Choose one of these as $W$ such that
$$
 Q(N,W)\gtrsim L^{-3}.
 \tag{3}
$$
By the lower cut all its sides have at least
$c_h(g_B(t)/t)\xi_i\gtrsim M^\kappa$ sites. On each axis of $W$,
a positive coordinate is either at most $5(1+1/h)\xi_i$ or at
least $28\xi_i/(1+1/h)$. Thus $K\times W$ has the claimed
relative gaps. Both products satisfy
$D(x)D(y)\asymp V|Z|$ throughout $K\times Z$ for $Z=N,W$.

For **every** $x\in K$ the squared triangle inequality, multiplied
by the two probability weights and summed over $N\times W$, gives
$$
 p(x) Q(N,W)
 \le 2 p(W) Q(\{x\},N)+2 p(N) Q(\{x\},W).
 \tag{4}
$$
In particular one choice $Z$ gives
$Q(\{x\},Z)\gtrsim L^{-3}/V$. Since
$Q(\{x\},N)\lesssim L^{12}/V$ by
[Probes (4)](../mixed-comparison/probes.md), if $p(W)\le L^{-16}$
we always have this conclusion with $Z=W$. Otherwise the plane
maximum and plane tails imply the additional size and location
claims in part 3. Summing (4) over $x\in U$ also gives a choice
$Z_*$ with $Q(U,Z_*)\gtrsim L^{-3}$.

## 4. Uniformity over the temperature intervals

Choose $0<\delta<\min(\kappa-\rho-\alpha,\kappa-\nu,1)/2$.
Take $h$ as in §2. Either the three-coordinate test on $\{x\}\times Z$
or the six-coordinate test on $U\times Z_*$ has maximum at least
$c m L^{-3}/(V|Z|)$, with $Z=Z_*$ in the second test. This exceeds
$M^{-40}$ since $t\le M^2$ and all coordinates have magnitude at most
$M^5$. By (1) the lower bound
$$
 D(x)D(y) R_B(t;x,y)\gtrsim m L^{-3} M^{-\delta}
 \tag{5}
$$
therefore holds except on a fraction $\eta^2$. For $U\times Z_*$
discarding a fraction $\eta$ of first sites leaves at most a
fraction $\eta$ of bad partners in each remaining row.

For the uniform lower envelope at $B$, write $R=P_0-U_0$ where
$P_0$ is the sum of cross products and $U_0$ is the corresponding
negative fourth cumulant sum, as in
[Persistent §1](../mixed-comparison/persistent.md). Both increments
$\Delta P_0,\Delta U_0$ between the endpoints of $I_B$ are
nonnegative. Their sum dominates the entrywise oscillation of
$R_B$, and has total sum at most
$C m L^{3/2} M^{\nu-\kappa}$ by the calculation of
[Persistent (2),(6)](../mixed-comparison/persistent.md).
The upper bound of [Rectangles (2)](../mixed-comparison/rectangles.md)
applies to this nonnegative sum. It is a fixed linear combination
of the same moments and products at two temperatures. For each
$x\in K$ use its dyadic product box times $Z$. Even when the
box extends slightly outside $K$ the gaps stay at least one quarter
of the larger absolute coordinate for large $h$. Its six side
lengths are $\gtrsim M^\kappa$ and its volume is comparable to
$V|Z|$. Consequently on the whole product
$$
 D(x)D(y)\operatorname{osc}_{I_B}R_B(\cdot;x,y)
 \lesssim m L^{27/2} M^{\nu-\kappa}+O(M^{-70}).
$$
The aligned part at each temperature costs at most $C t^2 L^9$ in
the same weights by [Contacts (8)](../mixed-comparison/contacts.md).
Both errors are negligible in (5). Here $m=2t^3g_B(t)$ with
$t,g_B(t)\gtrsim M^\kappa$. At $A$ the weighted supremum over
all of $\mathscr D$ and all of $I_A$ is at most
$C m L^{27/2} M^{\alpha-\kappa}$ by
[Probes (4)](../mixed-comparison/probes.md) and
[Persistent (6)](../mixed-comparison/persistent.md). The strict
power margins prove membership of the retained pairs in $\mathcal E_t$.

## 5. Common boxes across centers

For fixed $M$ the ordered tuple of six one-coordinate intervals
specifying $U,N$ takes at most $O_h(L)$ different values as $t$
varies. In fact each of the six absolute coordinates used to pick
the intervals is nondecreasing, visiting $O_h(L)$ intervals. Thus
the total number of changes is bounded by the sum for the six
coordinates. The box $W$ is chosen from $O_h(L^3)$ possibilities
and $Z_*$ has just two choices. Ties can be resolved in a fixed
order. All selections are measurable by monotonicity of the lengths
and continuity of correlations, with countable lattice sums. There is consequently
a single tuple on a set $T$ of probability at least $cL^{-4}$.
To obtain the count of disjoint intervals, further restrict for the
count only to a dyadic band $G\le g_A(t)<2G$ at the cost of a factor
$O(L)$ in the mass bound. The density is at most
$C M^{-\lambda}/G$ by
[Rectangles §3](../mixed-comparison/rectangles.md).
Covering by intervals of radius $4G M^{\max(\alpha,\nu)}$ about a
maximal set of centers at mutual distances greater than that radius
gives the stated count.

This is a necessary condition for a gap of widths. The estimates
do not preclude a change in the overall scale of the mixed
correlations between models. No comparison of those scales, or
vanishing of the signed thermal mean, follows here.

## 6. Finite checks

Run `python -I -B check_dense.py` in this directory. The script
enumerates the $2^{12}$ spin configurations of a $2\times2\times3$
periodic graph at $e^{2K_i}=2,3,5$. For the symmetrized third-axis
bond energy it checks the conditional-variance inequality for all
49,140 choices of a site and a nonempty set, and (4) for all 34,992
choices of a site and two ordinary coordinate boxes. It also checks
the Lagrange denominator bound for 187,806 subsets at the indicated
finite line sizes, and the exact polynomial recovery at extremal
subsets. An initial geometric test with $h=16$ showed that this
coarse partition can put part of $U$ outside the stated corner.
The proof takes $h$ arbitrarily large to meet the interpolation
bound. The final geometric test uses $h=32,64,128$ and checks
136,776 endpoint gaps in the enlarged cells. These calculations
do not verify the infinite-volume input or the asymptotic claims.

## 7. Either a dense set of exact reflected pairs or simultaneous signs

Combine the propagation argument with [Mirrors (2)](mirrors.md).
Use the parameters and assumptions of §1. There is a set of centers
of original $\pi_{A,M}$ probability at least $cL^{-4}$, containing at
least $cM^{\lambda-\max(\alpha,\nu)}L^{-5}$ centers with disjoint
interval unions. On that set one of the following two conclusions
holds, with the same alternative and boxes at every retained center.
The selection in this section is separate from that in §1.

* **Reflected pairs.** There is a positive box $U$ inside $K$, with
  side lengths $\asymp\xi_i$, such that at least $(1-\eta)|U|$ sites
  $x\in U$ pass the test below at the exact pair $(x,-x)$. One may
  independently require a fraction at least $1-\eta$ of
  $U\times(-U)$ to pass.
* **All signs.** There are positive boxes $U$ as above and $W$
  with sides $\gtrsim \xi_i g_B(t)/t\gtrsim M^\kappa$. On each
  axis the intervals are separated by at least $c\xi_i$ and the
  distance of $W$ from zero is comparable to its length along that
  axis. At least $(1-\eta)|U||W|$ absolute pairs $(x,y)\in U\times W$
  pass the test at **all** 64 pairs $(\epsilon x,\epsilon' y)$,
  $\epsilon,\epsilon'\in\{\pm1\}^3$, with coordinatewise signs.

Use $\mathcal Q=U\times(-U)$ in the first case, and the union of
the 64 products in the second. The test at $(z,w)$ is
$$
 \min_{b\in I_B} D(z)D(w)R_B^\perp(b;z,w)
 >M^\rho\sup_{a\in I_A,\,(z',w')\in\mathscr D\cup\mathcal Q}
                  D(z')D(w')R_A(a;z',w').
 \tag{6}
$$
The sets of passing absolute pairs can depend on the center. The
claim on the exact diagonal is established separately. It would
not follow by merely deleting a small fraction of $U\times(-U)$.

**Separation of absolute coordinates.** Use the good centers of §3.
Let $H'$ consist of all sites satisfying the two absolute cuts of
$H_0$, without the exclusion of the positive range $[5\xi_i,28\xi_i]$.
For sufficiently small $c_0$, $Q(H',H')\ge9/10$ as in §3.
Take $c_j=12+(j-1/2)/20$, $1\le j\le20$. Delete from $H'$ the
sites satisfying $\bigl||y_i|/\xi_i-c_j\bigr|<1/50$ for some axis $i$, giving
$H_j$. For each individual site at most three indices delete it,
by the disjointness of the intervals. Hence
$\sum_j Q(H_j,H_j)\ge20(9/10)-6=12$, and some $j$ gives
$Q(H_j,H_j)\ge1/2$.

For this $j$ use the dyadic product $U$ containing
$(\lfloor c_j\xi_i\rfloor)_i$. The factor $h$ in the subdivision
will be taken sufficiently large, in particular $h\ge10^5$.
Then $U\subset K$ and $p(U)\gtrsim1$. By conditional variance
$Q(U,H_j)\gtrsim1$. Fold $y$ to $-|y|$ by Mirrors (2), retaining
at least one eighth of this sum. A positive dyadic product $W$
meeting $|H_j|_{\rm coord}=\{(|y_i|)_i:y\in H_j\}$ therefore gives
$$
                    Q(U,-W)\gtrsim L^{-3}.
 \tag{7}
$$
For every $x\in U,y\in W$, the absolute gaps satisfy
$$
 |x_i-y_i|\ge \xi_i/100,\qquad
 |x_i-y_i|\ge c_*\max(x_i,y_i),\qquad c_*=1/3000.
$$
Indeed $|x_i/\xi_i-c_j|\le 13/h+1/\xi_i$. If $y_i\le26\xi_i$,
the point of $W$ witnessing the intersection differs in this coordinate
by at most $26\xi_i/h$. If $y_i>26\xi_i$, the gap is at least
$y_i/2$. Thus every signed product has a fixed relative gap.

**The central dichotomy.** Pick a maximizer $(u,-v)$ of the full
$R_B(t)$ on $U\times(-W)$. Suppress $B,t$ for the moment. By
(7), $D(u)D(v)R(u,-v)\gtrsim m L^{-3}$. If $R(u,\tau v)$ is at
least $R(u,-v)/4$ for every coordinate sign vector $\tau$, all
64 products have such a peak up to a constant, by simultaneous
sign symmetry. Otherwise use the metric
$d(x,y)=\sqrt{R(x,y)/(G(x)G(y))}$ from §3, allowing zero distances.
Choose $\theta$ with $R(u,-\theta v)<R(u,-v)/4$. Then
$$
 d(u,-v)\le d(u,\theta u)+d(\theta u,-v)
 \le d(u,-u)+\tfrac12d(u,-v).
$$
The last inequality uses Mirrors (2), $G(\theta u)=G(u)$ and
simultaneous sign symmetry. We obtain
$$
 D(u)^2 R(u,-u)
 \ge \frac{D(u)G(u)}{4D(v)G(v)}\,D(u)D(v)R(u,-v)
 \gtrsim m L^{-3}
$$
because $D(u)G(u)\asymp s$ and $D(v)G(v)\le s$.

**Propagation and intervals.** Keep $\delta$ from §4. For every
product in the selected alternative the line argument of §2 works
with the radius $c_*hn/10$ in place of $hn/10$. In particular one
takes $k=\lceil120\log M/\log(c_*h/5)\rceil$ and increases the
fixed $h$ sufficiently for the interpolation cost with exceptional
fraction $\eta/64$. In the first alternative apply this argument also
to the three-variable function $x\mapsto R_B(t;x,-x)$ on $U$.
Indeed along one line the moving layers have heights $r$ and $-r$
and the other marks are at $0,\pm1$ on that axis. The changing gaps
are affine functions of $r$ of slopes of magnitude at most two.
Their real parts stay positive on the indicated disk about the
midpoint. Each transfer product therefore has the same uniform
analytic bound, including products of moments with both spins moving.
The lower bound on the maximum needed in (1) follows in every case
from the central peak, since all $D$-products are at most $C M^{30}$.
The weights are comparable throughout each product. Thus the lower
bound (5) holds at the center on the required fractions, using the
union bound on the 64 sign choices.

Use **the containing six-dimensional products** to control the errors
even on the diagonal. On each of them every pair has a gap at least
$c_*$ times the larger absolute coordinate. For the chosen $h$ this
is more than twice each varying interval length. Thus the argument
of §4 applied to the nonnegative increment sum
$\Delta P_0+\Delta U_0$ still gives a weighted oscillation bound
$C m L^{27/2}M^{\nu-\kappa}+O(M^{-70})$ throughout $I_B$.
The aligned term is bounded as in §4. Likewise the nonnegative
upper envelope $R_A(\min I_A)+\Delta P_{0,A}$ has total mass
$O(m M^{\alpha-\kappa}L^{3/2})$ by Persistent (6) and its proof.
Applying Rectangles (2) on each entire product gives weighted
supremum at most $C m L^{27/2}M^{\alpha-\kappa}+O(M^{-70})$
on $\mathcal Q$ throughout $I_A$. On $\mathscr D$ use §4.
The slack in $\delta$ proves (6) simultaneously. The argument of
§5 with the extra twenty choices and two alternatives completes
the common selection and disjoint-interval count.
