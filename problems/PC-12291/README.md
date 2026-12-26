# PC-12291 · Height-dependent exclusion and exact certificates for the Potts chromatic disk

Let $s=q-1$ and take the complete leaf-joined tree with branching $r\ge2$ and height $n\ge1$ from the question. I obtain the following partial results.

* No root has $|s|=r$, for **any** height or branching.
* Any exterior root satisfies
$$
 \log\frac{|s|}{r}\le
 \frac{\sqrt{b_r^2+4\pi^2}-b_r}{2h},\qquad b_r=\log(M_r/16),
$$
where for $r=2$ take $(M_r,h)=(3,n)$, and for $r\ge3$ take
$$
 M_r=(r^{r-1}-1-1/r)^r-1,\qquad h=n+1.
$$
In particular the relative logarithmic excess is at most $O(1/(n r^2\log r))$ with an absolute constant. This bound becomes small at large height even for fixed branching. It is an upper envelope for possible exceptions and does not assert their existence.
* The strict disk assertion holds through heights 64, 48 and 40 respectively for branching 2, 3 and 4 by an integer interval certificate. The graph sizes can be exponential in the work needed to follow one parameter arc.

[Royle and Sokal, Appendix B](https://arxiv.org/pdf/1307.1721) give the critical-orbit representation, prove accumulation on the circle, and report numerical tests through 12 for branching two. The result below uses their attracting-orbit theorem, adds an omitted-value estimate and supplies finite proofs without root finding. The strict inequality for all heights remains open.

## 1. The critical orbit and the boundary

Fix a color of the joined leaf. Let $A_j$ count colorings with the root in that color and $B_j$ count those with the root in one particular other color. Then
$$
 A_1=0,\quad B_1=1,\quad
 A_{j+1}=(s B_j)^r,\quad B_{j+1}=(A_j+(s-1)B_j)^r.
$$
These polynomial identities follow by independent choices in the branches for integer $q$ and extend identically. The chromatic polynomial is $(s+1)(A_n+s B_n)$. Its quotient by $s(s+1)$ is monic integral with constant term $\pm1$, since $B_j(0)=\pm1$ and $s^2$ divides $A_j$. Monicity also follows directly by inclusion-exclusion over edges, with the empty set giving the unique highest power. Thus a nontrivial root $s$ is an algebraic unit. Its complex conjugate is also a unit. Equality $s\bar s=r^2$ would make $r^2$ a rational integer unit, which is impossible.

Use $z=r/s$. The ratio $Y_j=A_j/B_j$ evolves as
$$
 Y_1=0,\qquad
 Y_{j+1}=\left(1+\frac zr(Y_j-1)\right)^{-r}.
 \tag{1}
$$
For $s\ne0$, $A_j,B_j$ have no common zero by the recursion. Thus a root in the exterior requires $Y_n=-s$, apart from the irrelevant factor $q$. For $0<|z|<1$ the orbit starting at infinity and then $Y_1=0$ converges to one without landing there by Corollary B.5 of the cited paper. In particular after $Y_1$ it never takes infinity or zero, since this would make it periodic. All iterates are holomorphic on the disk, with $Y_j(0)=1$ for $j\ge2$. Also $1-Y_j$ has order $j-1$ at zero: the linear part of (1) in $Y_j-1$ is $-z(Y_j-1)$ and the next term is of order $z^2(Y_j-1)^2$.

## 2. An omitted-value estimate

Suppose $F$ is holomorphic on the unit disk, vanishes to order $h$ at zero and omits zero and one on the punctured disk. Then for $0<|z|<1$, with $d=h\log(1/|z|)$,
$$
 \log |F(z)|\le\log 16-d+\frac{\pi^2}{d}. \tag{2}
$$
Here are details with the normalization fixed. The elliptic modular function is the covering of the sphere punctured at $0,1,\infty$ by the upper half-plane, with deck group $\Gamma(2)$ modulo sign. See [McMullen, Theorem 2.9 and the following discussion](https://people.math.harvard.edu/~ctm/math213b/home/course/course.pdf). In the nome $u=e^{\pi i\tau}$ the cover factors through the punctured disk, by translation by two. The resulting covering is
$$
 L(u)=16u\prod_{m\ge1}\left(\frac{1+u^{2m}}{1+u^{2m-1}}\right)^8
$$
by [DLMF 23.15.6](https://dlmf.nist.gov/23.15#E6) and [20.5.2–3](https://dlmf.nist.gov/20.5#E2). Take the local inverse at zero with $L'(0)=16$. It gives a lift of $F$ near zero. This lift continues to the punctured disk: paths lift under the covering and the generator around the origin has trivial monodromy on this chosen lift by the local inverse. After filling in zero the lift maps the disk to itself with a zero of order $h$. The iterated Schwarz lemma bounds its modulus by $|z|^h=e^{-d}$.

In the product formula bound each numerator by $1+e^{-2md}$ and each denominator from below by $1-e^{-(2m-1)d}$. The sum of the numerator logarithms is at most $(2d)^{-1}\int_0^\infty\log(1+e^{-x})dx$ by decreasing right sums. The sum of negative denominator logarithms is bounded by $(2d)^{-1}\int_0^\infty-\log(1-e^{-x})dx$ by midpoint convexity. The two integrals are $\pi^2/12$ and $\pi^2/6$ by expansion and the Basel sum. This proves (2).

At an exterior zero, $Y_n=-s$ implies $Y_{n+1}=(-s)^r$. For $r=2$ apply (2) to $1-Y_{n+1}$, whose modulus there is at least three. For $r\ge3$ go one step further. The function $1-1/Y_{n+2}$ has the required omissions and order $n+1$, and at the specified zero has modulus at least
$$
 \left(\frac{|s|^r-|s|-1}{|s|}\right)^r-1\ge M_r.
$$
Solving the quadratic inequality (2) proves the bound. The order quoted follows from $b_r\sim r^2\log r$.

## 3. Integer certificate on the multiplier circle

Consider $F_j(z)=1+zY_j(z)/r$. It has no poles on $|z|<1$ by Section 1. We enclose every denominator of (1) away from zero on the circle, and keep each $F_j$ away from the nonpositive real ray on that circle. Then $F_j$ has boundary winding zero and no poles in the closed disk. The argument principle gives no zeros there. Together with Section 1 this certifies the claimed strict disk for that $j$. Checking the denominators only through the preceding iterate suffices.

Here is the complete algorithm of [check.py](check.py). Parameterize the upper semicircle by two quarter circles
$$
 z=\frac{\pm(1-t^2)+2it}{1+t^2},\qquad 0\le t\le1.
$$
Use conjugation below. On each dyadic interval of depth $k$ the midpoint image plus radius $2^{-k}$ encloses the arc since the speed is at most two. Round both center coordinates down to the grid of step $1/S$, $S=2^{92}$, adding $2/S$ to the radius. Suppose $Y_j$ is within $E$ of $A$ and $z$ within $w$ of $Z$. For $b=0,1$ enclose $1+z(Y_j-b)/r$ around $1+Z(A-b)/r$ with pre-rounding radius
$$
 (E+w|A-b|)/r
$$
using $|z|=1$. The script rounds radii up, uses integer square-root bounds, and adds $2/S$ whenever rounding a complex center. For $b=0$ accept the ray test if the real part of the center exceeds its radius or the absolute imaginary part exceeds the radius. For $b=1$, if the lower modulus bound on the denominator disk is $m>0$ and its radius is $R$, applying the inverse power costs at most $rR/m^{r+1}$ by integration along a line segment. The inverse power of the center itself is computed by Gaussian integer powers and rational division. No floating-point decision is used. An inconclusive arc is bisected, including whenever a radius gets too large. The run fails if depth 55 is insufficient.

Run `python -B -I -X utf8 check.py` with standard Python. The accepted upper-half arc counts are 24672, 10511 and 6043, with maximum depths 15, 14 and 13. The [output](check_output.txt) covers every height up to the printed maxima. The bound of Section 2 applies also outside these finite ranges.
