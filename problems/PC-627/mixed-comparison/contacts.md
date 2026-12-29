# What the spin identities at the two ends of a bond determine

For the cubic ferromagnet in [Persistent](persistent.md) take a single
bond from $0$ to $b=e_i$ and set
$$
 G(x)=\langle\sigma_0\sigma_x\rangle,\quad
 s=\sum_xG(x),\quad p(x)=G(x)/s,\quad g=G(b),\quad
 R_i(x,y)=\operatorname{Cov}(\sigma_0\sigma_b,\sigma_x\sigma_y),\quad
 A_i=\frac1{2s^2}\sum_{x,y}R_i(x,y).
$$
We work at fixed positive ratios and large subcritical levels.
Constants may depend on the ratios. In particular $g$ stays in a
compact subinterval of $(0,1)$ by GKS and the single-site conditional
probabilities at bounded couplings.

The bond identities put the Gram vectors on a sphere and determine
their projection on a diameter. We separate the corresponding
nonnegative part of the mixed response **entry by entry**. Its
total contribution to $A_i$ is at most $C_J(1+\log s)^3/s$. Hence
it cannot account for a power discrepancy. This also gives an
explicit relative error on dropping that part of the thermal width.

## 1. A translation estimate from the two-point function

For each coordinate unit vector $b$,
$$
 \boxed{\quad
 \sum_x \frac{(G(x-b)-G(x))^2}{G(x)}
       \le C_J (1+\log s)^3 .
 \quad}                                                        \tag{1}
$$
We use coordinate monotonicity from [Planes §2](../fixed-ratios/planes.md)
and the [infrared Fourier bound](../fixed-ratios/thermal.md).
Write $f_z(n)=G(z+nb)$ for $z_i=0$, $S(n)=\sum_z f_z(n)$ and
$D_n=S(n)-S(n+1)\ge0$ for $n\ge0$. For $N\ge1$,
$$
 \sum_{n=0}^{N-1}D_n=S(0)-S(N)
 =\int_{-\pi}^\pi (1-\cos(Nu))\widehat G(ub)\frac{du}{2\pi}
 \le C N .                                                       \tag{2}
$$
Use $\widehat G(ub)\lesssim u^{-2}$ and split at $|u|=1/N$.

By GKS the adjacent values are within a factor $1/g$ of one another.
By reflection it suffices to sum the forward differences at $n\ge0$
with denominator $f_z(n)$. Outside $\|z+nb\|_\infty\le s^2$ the
total cost is at most $6s e^{-s}$ by the plane tails and
$\max\xi_i\le s$. Put $L=\lceil\log s\rceil$. For $n\le C_0L^2$
use $(f_z(n)-f_z(n+1))^2/f_z(n)\le f_z(n)-f_z(n+1)$ and (2).
For larger $n$ apply the transfer argument in
[Rectangles §2](rectangles.md) to this **single** two-point function
on $[n,n+\lfloor n/4\rfloor]$. Its only fixed layer is zero.
A polynomial of degree $\lceil200L\rceil$ approximates it on the
integers with error at most $s^{-100}$. The maximum on the integers
is $f_z(n)$. Taking the absolute constant $C_0$ sufficiently large
allows the same Markov rounding estimate and gives
$$
 f_z(n)-f_z(n+1)\le C L^2 f_z(n)/n+C s^{-100}.
$$
Multiply by $(f_z(n)-f_z(n+1))/f_z(n)\in[0,1]$ and sum. The absolute
errors cost $O(s^{-94})$. By (2) each dyadic range of $n\ge1$
contributes $O(1)$ to $\sum_{1\le n\le s^2}D_n/n$. This proves (1).
In particular the squared Hellinger distance of the two translated
probability rows is $O_J(L^3/s)$ under either convention for the
factor of two.

## 2. The sphere and the exactly determined part

Define
$$
 d_{xy}=\frac{R_i(x,y)}{G(x)G(y)},\qquad
 a^2=\frac{1-g^2}{4g},\qquad q=\frac{1-g}{1+g},\qquad
 r_x=\frac{G(x-b)}{G(x)} .
$$
By [Domination §1](../thermal-weight/domination.md) or
[Shells (2)](../width-ratios/shells.md), $d_{xy}$ is a squared
Hilbert distance. Indeed if $Y$ denotes the representation for the
single bond then $d_{xy}=A_i\|Y_x-Y_y\|^2$.
Using $\sigma_0^2=\sigma_b^2=1$ gives
$$
 d_{0x}=r_x-g,\qquad d_{bx}=1/g-r_x,\qquad
 d_{0x}+d_{bx}=d_{0b}=4a^2.                                   \tag{3}
$$
By the parallelogram identity all points lie at distance $a$ from
the midpoint of the two root vectors. Translate that midpoint to
zero and divide by $a$ to obtain unit vectors $Z_x$, with
$Z_0=-Z_b=u$. Write
$$
 t_x=\langle Z_x,u\rangle=1-\frac{r_x-g}{2a^2},\qquad
 l_x=\sqrt{1-t_x^2},\qquad Z_x=t_xu+l_x V_x.
$$
Here $V_x$ is a unit vector perpendicular to $u$ when $l_x>0$.
If $l_x=0$ take any such vector, adjoining a dimension if necessary.
Their only relevant inner products are computed from $d_{xy}$ and the
known projections. Set
$$
 \begin{split}
 R_i^\parallel(x,y)&=a^2G(x)G(y)
          [(t_x-t_y)^2+(l_x-l_y)^2],\\
 R_i^\perp(x,y)&=2a^2G(x)G(y)l_xl_y(1-\langle V_x,V_y\rangle).
 \end{split}                                                     \tag{4}
$$
These are nonnegative and add to $R_i$. The first includes the
change of transverse **length** as well as the longitudinal projection.
It is the response obtained by aligning all transverse directions.
It is determined by $G$ alone. In particular the second term is
zero whenever a site is a root. This term can always be computed
as $R_i-R_i^\parallel$ without selecting a representation.

Use $\mathbb E_p r=1$, whence $\mathbb E_p t=q$.
Let $\bar l=\mathbb E_p l$ and $d\nu_i=l\,dp/\bar l$ for positive
$\bar l$. Summing (4) and dividing by $2s^2$ yields
$$
 \begin{aligned}
 B_i^\parallel
   &=a^2(\operatorname{Var}_p t+\operatorname{Var}_p l)
     =q-a^2\bar l^2,\\
 B_i^\perp
   &=a^2\bar l^2\left(1-\left\|\mathbb E_{\nu_i}V\right\|^2\right),
       \qquad A_i=B_i^\parallel+B_i^\perp .
 \end{aligned}                                                   \tag{5}
$$
Here $a^2(1-q^2)=q$. By (1), $\operatorname{Var}_p t=O_J(L^3/s)$.
Although $l$ has an unbounded derivative at the endpoints, one has
$$
 |l_x-\sqrt{1-q^2}|
   \le 2 |t_x-q|/\sqrt{1-q^2}
$$
by rationalizing the difference. Thus $\bar l$ is bounded away from
zero at large levels and
$$
 \boxed{\qquad c_J/s\ \le\ B_i^\parallel
              \le C_J L^3/s,\qquad
 0\le 1-B_i^\perp/A_i\le C_J s^{-1/2} L^3 .\qquad}              \tag{6}
$$
The lower bound uses $p(0)=1/s$ and $t_0=1$. For the individual
relative bound use $A_i\asymp_J\mathcal A\gtrsim_J s^{-1/2}$
from [Comparison (1)](../width-comparison/comparison.md).

## 3. Error on the width and the remaining question

Put $\mathcal A=\sum_i J_i A_i$ and
$\mathcal A^\perp=\sum_i J_i B_i^\perp$. The thermal lower bound
$\mathcal A\gtrsim_J s^{-1/2}$ in [Windows (1)](../width-ratios/windows.md)
gives the same aggregate relative error $C_J L^3/\sqrt s$.
Use $\mathcal A$ itself below a fixed cutoff chosen so this error
is at most $1/2$ above it. For the width $W^\perp$ using this
modified denominator in place of $\mathcal A$,
$$
             0\le W^\perp/W-1
             \le C_J M^{-1/3}(1+\log M)^3 .                    \tag{7}
$$
Above $s=M^{2/3}$ use the relative error. Below that level the
absolute difference is bounded by
$C_J M^{-2}\int_1^{M^{2/3}} (1+\log s)^3\,ds$
since $1/\mathcal A\lesssim\sqrt s$. Divide by $W\gtrsim 1/M$.
This is an error bound for the **ordinary** thermal width.
For reverse widths the earlier comparison still has a bounded
multiplicative loss, enough on the logarithmic scale.

Thus the desired sublogarithmic comparison is equivalent to comparing
the widths formed only from the **transverse directions** in (5).

## 4. A uniform bound on the part determined by the two-point function

We can also exclude that part in individual weighted probes, uniformly
over the **entire** lattice. Let $D(z)=\prod_j(1+|z_j|)$. Then
$$
 \boxed{\quad
 \sup_{x,y}D(x)D(y) R_i^\parallel(x,y)\le C_J s L^9 .
 \quad}                                                         \tag{8}
$$
Write $h(z)=|G(z-b)-G(z)|$. We first strengthen (1) to
$$
             \sup_z D(z) h(z)^2/G(z)\le C_J L^9.                 \tag{9}
$$
Outside the cube of radius $s^2$ use $h\le C G$ and the plane
tail bound as in [Probes (4)](probes.md). In the cube choose
three intervals **starting at** the coordinates $z_j$ and extending
outwards by $\lfloor |z_j|/128\rfloor$ sites for $|z_j|\ge10^9L^2$.
Keep singletons elsewhere. Throughout the product $U$ we have
$G(w)\le G(z)$ by coordinate monotonicity. The sign of the difference
inside $h$ is fixed there by the same monotonicity. On every long line
the two terms have the polynomial approximation of
[Rectangles §2](rectangles.md), with the gap measured from the fixed
root layer or its unit translate. Thus the counting argument of
[Probes (4)](probes.md) in **three** coordinates gives at least
$c D(z)/L^6$ sites on which $h$ exceeds half its maximum on $U$,
unless that maximum is $O(s^{-100})$. In the latter case use
$h^2/G\le C h$. Otherwise
$$
 \frac{D(z)}{L^6}\frac{h(z)^2}{G(z)}
       \lesssim \sum_{w\in U}\frac{h(w)^2}{G(w)}\lesssim L^3.
$$
This proves (9) without dividing the polynomial approximation error
by a potentially very small correlation.

By (4) and the same rationalization as in §2,
$$
 R_i^\parallel(x,y)\lesssim_J
 \frac{h(x)^2}{G(x)}G(y)+G(x)\frac{h(y)^2}{G(y)} .
$$
Sum $G$ over the rectangle from zero to $z$ to see that
$D(z)G(z)\le s$. Combining with (9) proves (8).

## 5. The discrepancy must persist in the transverse part alone

Mix the two orientations of every bond with weights $J_i/2$,
writing $R^\parallel,R^\perp$ for the mixtures.
The estimate [Probes (1)](probes.md) still holds if the maximum
uses only $R^\perp$. In fact $D(x)G(x)\asymp_J s$ for its prescribed
first site, so by (8) the change of the normalized maximum is at most
$C_J L^9/s$. This is negligible even compared with its lower bound
$c_J\mathcal A/L^3$.

In [Rectangles (1)](rectangles.md) one can replace $R_B$ by
$R_B^\perp$ while keeping **all** of $R_A$ on the right. The same
holds in [Probes (6)](probes.md), with the same boxes and intervals
for sufficiently large $M$. Indeed the weighted lower bound on the
selected product $Q'$ is $c m_B(t)/(1+\log M)^C$ by that proof.
The aligned terms cost at most $C t^2(1+\log M)^9$ uniformly at
$s_B\asymp t^2$. Since $m_B(t)\gtrsim t^3 M^\kappa$ this costs
a vanishing fraction, with the strict margin in the comparison
absorbing the loss. For the unweighted minimum, use also that
$D(x)D(y)$ varies by at most a constant factor on $Q'$ by its dyadic
construction. Thus the conclusion holds for **all** positions and
temperatures in those tests.

We do not have a comparison controlling the transverse directions
for general fixed ratios. The identities (3) explain one obstruction
to interpreting the arrays of [Obstruction](obstruction.md) as spins.
