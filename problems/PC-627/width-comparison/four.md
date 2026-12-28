# Four transitions suffice

Use $A,P,p,u=p*p,d,V$ from [Diffusive decay](heat-kernel.md) and the
cell mass square sum $K$ from [Collision §2](collision.md). At every
$s\ge2$, for **every** starting point $x\ne0$ and integer $j\ge2$,
$$
 \boxed{\qquad
 1\le\frac{P^{2j}(x,x)}
            {A(x)\sum_yP^j(x,y)^2}\le C_J .
 \qquad}                                                       \tag{1}
$$
Thus two independent walks of two steps each, tested for equality
of their endpoints, provide the normalization for a four-step return.
This sharpens [Collision (1)](collision.md), whose longer proof route
does not need the higher inverse moment. The uniformity in $x$ includes
the coupled limit of large $s$ and large displacement.

## 1. Weighted mass of a mixture near zero

For any mixture $\nu$ of rows of $P$, set $\alpha(z)=\nu(z)/A(z)$ on
$X=\mathbb Z^3\setminus\{0\}$ and zero at the origin. We claim
$$
 \sum_{0<d(z)\le1}\alpha(z)\le C\sqrt{K(\nu)},\qquad
 K(\alpha)\le C K(\nu).                                         \tag{2}
$$
The second bound follows from the first since $A$ is bounded below
on $d>1$. We extend $K$ to finite positive measures by the same sum
of squares.

First, for some small $\gamma>0$, uniformly over the translation $v$,
$$
 \sum_{w:\,0<d(w)\le1}p(v-w)\,d(w)^{-1-\gamma}\le C .
$$
Indeed fill the origin with $(\max_i L_i)^{1+\gamma}$ in the truncated
inverse power. By coordinate monotonicity and [interval rearrangement](../thermal-weight/domination.md)
the convolution is maximal at zero. The extra term there is bounded by
$(\max L_i)^{1+\gamma}/s\le C$ by [Growth (G1)](../layer-comparison/growth.md)
if $\gamma<5/93$. For the other terms sum the all-radius inverse
estimate of [Uniform](uniform.md) on dyadic shells with
$\gamma<\delta$. Bounded levels are immediate by bounded lengths.
By Hölder and the exponential tails of $p$, for some small $a>0$,
$$
 \sum_{0<d(w)\le1} p(v-w)/A(w)\le C e^{-a d(v)} .                \tag{3}
$$
Use $1/A(w)\le1+2/d(w)$, and decrease $a$ further so that
$\sum p(v)e^{a d(v)}\le C$.

For one row use the Gram vectors $Y_v$ from [Diffusive decay §1](heat-kernel.md).
They satisfy $\sum p(v)Y_v=0$ by the zero row sums of the centered
matrix, and $\sum p(v)\|Y_v\|^2=1$. Write $h(v)=e^{-a d(v)}$.
The squared triangle bound on $\|Y_v-Y_b\|^2$ through the zero vector,
followed by (3) on the other endpoint, gives
$$
 \sum_{0<d(w)\le1} P_x(w)/A(w)
 \le C\sum_v p(v)h(v)\|Y_v\|^2 .
$$
To control the right side put $m=\sum p h$ and
$\bar Y=m^{-1}\sum p h Y$. Since $\sum p/h\le C$, $m\ge c>0$
and centering gives
$\|\bar Y\|^2\le(\sum p/h)\sum p h\|Y-\bar Y\|^2$. Thus
$$
 \sum p h\|Y\|^2\le C\sum p h\|Y-\bar Y\|^2
 =\frac C{2m}\sum_{v,b}p(v)p(b)h(v)h(b)\|Y_v-Y_b\|^2
 \le C'\sum_w P_x(w)h(w).
$$
The last step uses $h(v)h(b)\le h(v-b)$. Both extremes of the
comparison are linear in the row. Average over the starting law and
apply Cauchy–Schwarz over cells, since the cell suprema of $h$ have
bounded square sum. This proves (2).

## 2. A weighted square estimate for translated convolutions

There are $\varepsilon>0$ and $C$ such that for any $z$, if
$0\le g(w)\le u(w-z)$ and $\sum_w g(w)=q\le1$, then
$$
 \sum_{w\ne0}g(w)^2/A(w)\le C q^\varepsilon/V .                 \tag{4}
$$
Here is the role of the strict power in [Uniform](uniform.md).
For $1\le k\le V$ and any set of $k$ sites,
$$
 p(E)\le C(k/V)^\sigma,\qquad
 \sigma=(1+\delta)/(3+\delta)>1/3 .
$$
We can decrease $\delta$ so $\sigma<1/2$. Discard sites where at
least two of $(1+|w_i|)/L_i$ are below $\eta=(k/V)^{1/(3+\delta)}$.
Each contributing pair has $\eta L_i,\eta L_j\ge1$ and the cost is
$O(\eta^{1+\delta})$ by the two-strip estimate at large $s$. On the
remainder use the plane bound [Profile (4)](profile.md) along the
smallest coordinate in these scaled units, giving $1/(V\eta^2)$
per site. Bounded levels are again covered by increasing $C$.

Repeat the split into $k$ largest entries and the rest in
[Four steps §1](steps.md), now summing
$\sum_{l>k}p^*(l)^2\le C V^{-2\sigma} k^{2\sigma-1}$.
This gives $u(E)\le C(k/V)^{2\sigma}$. In the notation
$\ell\le m\le n$ for the ordered lengths, for $l\le V$ we obtain
$$
 g^*(l)\le C\min\{(sn)^{-1}, V^{-2\sigma}l^{2\sigma-1},q/l\}.
$$
Bound the weighted sum by decreasing rearrangement as in
[Four steps §2](steps.md). For $l>V$ the reciprocal weight is bounded
and the cost is $O(q^2/V)$. For $l\le V$ the volume term costs at most
$$
 \frac C{V^2}\sum_{l\le V}q^\varepsilon
  (V/l)^{(1-2\sigma)(2-\varepsilon)+\varepsilon+1/3}
 \le C' q^\varepsilon/V
$$
for small $\varepsilon>0$ because the exponent at zero is strictly
less than one. For example choose
$0<\varepsilon<\min(1/156,4\delta/[3(1+\delta)])$ throughout.
For the axis and plane terms the estimate
[Four steps (4)](steps.md) gives a bound
$C V^{-1}(\ell m/s^2+\sqrt{m/s})(1+\log V)$ without any $q$ gain.
Here one may use the weaker exponent $1/3$ for $g^*$. For $l\le V$
the envelope $b_l$ of that reference is at least $c/V$:
$sn\le C V$ follows from both smaller lengths being at least
$c\sqrt s$ for large $s$. Thus interpolating the entrywise bounds
$C b_l$ and $q/l$ in the square costs at most an extra factor
$C (q V)^\varepsilon$. Since $n\le C s^{25/26}$ and $V\le s^3$,
any sufficiently small $\varepsilon$ (in particular $3\varepsilon<1/52$
for this part) works. This proves (4).

## 3. Convolution and the collision comparison

For any finite positive measure $\alpha$ on the lattice,
$$
 \sum_{w\ne0}\frac{(\alpha*u)(w)^2}{A(w)}
    \le C K(\alpha)/V,                                         \tag{5}
$$
where cells now include the origin if needed. Indeed for $z,z'$ at
distance $D=d(z-z')$, at each $w$ one of the two distances to the
centers is at least $D/2$. Restrict the corresponding translate of
$u$ to this tail, of mass at most $C e^{-cD}$. By (4) and weighted
Cauchy–Schwarz against the unrestricted other translate,
$$
 \sum_{w\ne0} u(w-z)u(w-z')/A(w)\le C e^{-c'D}/V .
$$
The induced matrix of cell suprema has row and column sums $O(1/V)$,
so (5) follows by $2ab\le a^2+b^2$.

For $j\ge2$ put $\nu=P^{j-1}(x,\cdot)$ and $\alpha=\nu/A$ as in (2).
This measure is finite by [Four steps (2)](steps.md). The row $\nu$
is even by random ordering and $A(-z)=A(z)$ by exchange of roots
and translation. Thus dropping the conditioning in the numerator gives
$\nu P\le\alpha*u$ with both orientations included. Combining (5),
(2) and [Collision (3)](collision.md) gives
$$
 \sum_y(\nu P)(y)^2/A(y)\le C K(\nu)/V
      \le C' K(\nu P)/V\le C''\sum_y(\nu P)(y)^2.
$$
The left side is $P^{2j}(x,x)/A(x)$ by detailed balance and dominates
the unweighted square sum. This proves (1).

For clarity, the improvement in §2 also yields $\sup_{x,w}P^3(x,w)\le C/V$.
In [Four steps (5)](steps.md) at $r=2,k=1$, both $P^2_x$ and $v_E$
satisfy the same strengthened rearrangement bound as $u$ by averaging
translates with bounded total weight. Apply the summation for (4) at
$q=1$ to their product. Thus [Diffusive decay (1)](heat-kernel.md)
already holds for $k=4$ by one step of reversibility.
