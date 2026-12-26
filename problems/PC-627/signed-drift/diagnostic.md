# What the spatial inequalities alone allow

The following is a test of the implications of the estimates in [Folding](folding.md) and [Spatial drift](spatial-drift.md). It is **not** a pair of Ising models. It shows that matching the entire two-point row at each large susceptibility, even with several positivity and spatial estimates for the response, is insufficient if the response is allowed to be specified separately. In the actual model the current law links the two.

## 1. A common row

Use $0<z\ll1$, $g=1/100$, $r=\|x\|_1$ and
$$
 G_z(0)=1,\qquad G_z(x)=g e^{-zr}\frac{1+zr}{1+r}\quad (x\ne0).
$$
It is increasing as $z$ decreases. It is positive definite since it is the sum of $(1-g)\mathbf1_{x=0}$ and
$$
 g e^{-zr}\left(z+\frac{1-z}{1+r}\right).
$$
Indeed $(1+r)^{-1}=\int_0^\infty e^{-t(1+r)}dt$, and $e^{-u\|x\|_1}$ is a product of positive definite one-dimensional geometric kernels, whose Fourier series are $(1-e^{-2u})/(1-2e^{-u}\cos p+e^{-2u})$ for $u>0$. The axis lengths all equal $1/z$. Let $s=\sum_xG_z(x)$ and let $B$ be any central coordinate-plane sum. As $z\downarrow0$,
$$
 s\sim12g/z^2,\qquad B\sim8g/z .
$$
For the first formula there are $4m^2+2$ sites at positive radius $m$ and the rescaled sum uses $\int_0^\infty t(1+t)e^{-t}dt=3$. The second uses $4m$ sites and $\int_0^\infty(1+t)e^{-t}dt=2$. Thus large $s$ uniquely specifies $z$, independently of the response chosen below.

In fact the plane sums $B_n=\sum_{x_i=n}G_z(x)$ obey the two-sided plane bound and the shift inequality from [Planes](../fixed-ratios/planes.md) for sufficiently small $z$. The representation above gives $B_{n+l}\le e^{-zl}B_n$ for $n,l\ge0$ and
$$
 B_n e^{zn}\ge g z(1+4Q),\qquad Q=\sum_{m\ge1}m e^{-zm}.
$$
To see that the latter is at least $B/2$, put $P=\sum_{m\ge1}e^{-zm}$ and $H=\sum_{m\ge1}e^{-zm}/(1+m)$. Then
$$
 B=1+4g[zQ+(1-z)(P-H)].
$$
Now $zQ=1/z+O(z)$ and $P=1/z+O(1)$ by the geometric sums, while $H\to\infty$. Hence $2gz(1+4Q)-B\to+\infty$.

## 2. A family of responses

Independently choose $1/3\le p\le1/2$. This $p$ labels mathematical examples and is unrelated to the smoothing power, which stays two. Set
$$
 A_p(x)=(1-e^{-zr})^p,\qquad \mathcal A_p=A_p(e_1).
$$
We take unit total directional weight. The following statements hold uniformly over the indicated choices for small $z$.

* $A_p$ increases in each absolute coordinate, has zero diagonal and is a squared Euclidean distance kernel. Indeed $1-A_p$ is a positive mixture of $e^{-jzr}$ for $j\ge1$ by the binomial series with nonnegative coefficients summing to one. The Gram vectors of this kernel divided by $\sqrt2$ realize the distances squared.
* $A_p(x)\le1-G_z(x)$ since $(1-u)^p\le1-pu$ and $G_z(x)\le g e^{-zr}$ away from zero. Also $q(r)=A_p(r)/(1-G_z(r))$ increases for $r\ge1$ and tends to one. It obeys even the reflected response inequality [Folding (4)](folding.md).
* The sink marginal bound [Folding (6)](folding.md) holds with $X$ of law $G_z/s$, including the two separate tails. In particular $q(k)\ge1-e^{-zk/2}$.

Here are details of the last two checks. Treat $r$ as real on $[1,\infty)$. For $t\ge1$ and $1\le b\le3t$,
$$
 \frac{|G_z'(t)|q(b)}{A_p'(t)}
 \le\frac{3^p g}{p(1-g)}
       \left[z+\frac{1-z}{1+t}+\frac{t}{(1+t)^2}\right]<1 .
$$
Use $1-e^{-zb}\le3(1-e^{-zt})$ and $1-e^{-zt}\le zt$ in the derivative ratio. Taking $b=t$ proves monotonicity. In the reflected inequality the two radii are $r=m+\|y\|_1$ and $r+1$. Integrate the estimate on $[r,r+1]$ with $b=2m+1$ when $r\ge1$. When $r=0$ that inequality is an equality.

For $u=zk\le1/2$, the probability missing from the two tails is at most $k B/s\le u$ for small $z$. But $A_p(k)\ge\sqrt{1-e^{-u}}\ge\sqrt{u/2}\ge u$. For $u\ge1/2$, sum the lower plane bound over the two tails. The result is at least $(3/5)e^{-u/2}$ for small $z$ since $B/s\sim 2z/3$ and rounding the first included index costs at most a factor $e^{-z}$. Meanwhile
$$
 1-A_p(k)\le\frac{e^{-u}}{1+\sqrt{1-e^{-u}}}
             \le (8/15)e^{-u/2}
$$
using $e^{-u/2}\le4/5$ and $\sqrt{1-e^{-u}}\ge1/2$. The upper bound on the two tails follows from the shift inequality as before.

## 3. Different widths nevertheless

Choose the inverse temperature separately by the same scalar derivative relation as for a current mixture,
$$
 d_p(s)=\int_s^\infty\frac{dy}{2y^2\mathcal A_p(y)},\qquad
 \beta=\beta_c-d_p(s).
$$
One may extend the positive $\mathcal A_p$ continuously down to $s=1$ and set $\beta_c=d_p(1)$. Only the large levels enter the argument. Then $\mathcal A_p(s)\asymp s^{-p/2}$, $d_p(s)\asymp s^{-1+p/2}$, and $1/z\lesssim s\mathcal A_p(s)$. The effective susceptibility powers are $\gamma_p=1/(1-p/2)$. For labels $p_A>p_B$, [Law (2)](../critical-comparison/law.md) gives
$$
 \lim 2D_n=(p_A-p_B)/2>0.
$$
The discrepancy is distributed over many doublings. Whenever $k=2^j\to\infty$ and $zk\to0$, $q(2k)/q(k)\to2^p$. Thus the mechanism in [Spatial drift (6)](spatial-drift.md) can actually occur for these input inequalities. All fixed labels share the same row at matched $s$, hence also the same axial lengths and sink marginals.

There is no asserted joint spin or current law, field-dependent reflection comparison, or derivative identity for each individual bond. In particular the family makes no claim about the truth of universality on the lattice. It isolates a missing input in a strategy that keeps only the scalar inverse derivative, the displayed spatial bounds and positive definiteness.
