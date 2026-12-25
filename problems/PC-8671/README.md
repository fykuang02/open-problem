# A flux-uniform Weyl inequality on disks with eccentric and mixed perforations

**PC-8671 · Partial result.** Let $D=B_R(p)$, and let $\Omega\subset D$ be a nonempty open set. Use the Friedrichs Dirichlet Aharonov–Bohm operator of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008671/) with pole $p$. Write $N_U(k)$ for the number of eigenvalues **at most** $k^2$ on a set $U$, counting multiplicities.

## Result

Assume that $D\setminus\Omega$ is covered up to area zero by finitely or countably many pairwise disjoint open pieces $U_i\subset D\setminus\Omega$ from the table. Orientations and centers are arbitrary. The cost $b_i$ has units of length.

| Piece | Condition | $b_i$ |
|---|---|---|
| Rectangle with sides $a,b$ | $p$ outside its interior | $(a+b)/\pi$ |
| Circular sector of radius $h$ and angle $0<\theta\le 2\pi$ | $p$ outside its interior, with a radial cut at $2\pi$ | $h(\theta+2)/(2\pi)$ |
| Disk of radius $h$ | $p$ outside its interior | $h(1+1/\pi)$ |
| Disk of radius $h$ | $p$ in its interior | $h(1+2/\pi)$ |

If $\sum_i b_i\le R/6$, then for every $k>0$ and every flux $0<\alpha<1$,

$$
N_\Omega(k)<\frac{|\Omega|k^2}{4\pi}.
$$

In particular a single hole of radius at most $R/[6(1+2/\pi)]$ is allowed anywhere it fits, including eccentric placements containing the pole. To illustrate the mixed case take an open disk with two closed holes removed. One is a disk of radius $0.08R$ centered $0.04R$ from $p$. The other is a square of side $0.04R$ centered $0.6R$ from $p$. Their combined cost is less than $0.157R$. A rectangular hole containing $p$ can also be split along a line through $p$ parallel to one side and charged for the two resulting rectangles.

The strict count implies the requested inequality for every $\gamma>0$ by integration against $\gamma(E-u)^{\gamma-1}\,du$ on $0<u<E$, with $k=\sqrt u$. Indeed the integral of $u/(4\pi)$ against this weight equals $E^{\gamma+1}/[4\pi(\gamma+1)]$. For $\gamma=0$ the strict-energy count is bounded by the inclusive count directly.

## 1. A quantitative centered disk bound

Put $K=kR$. The estimate needed here is

$$
\frac{K^2}{4}-N_D(k)>\min\{K^2/180,K/6\}. \tag{1}
$$

Write
$$
G_K(z)=\frac{\sqrt{K^2-z^2}-z\arccos(z/K)}{\pi}
\quad(0\le z\le K),
$$
extended by zero to the right. The angular orders are $|m-\alpha|$, $m\in\mathbb Z$. We use the upper bound $\#\{l:j_{\nu,l}\le K\}\le\lfloor G_K(\nu)+1/4\rfloor$ from [Filonov, Levitin, Polterovich and Sher, §2, Lemma 2.1](https://arxiv.org/pdf/2311.14072), valid for all $\nu\ge0$. Here $j_{\nu,l}$ are the positive zeros of $J_\nu$.

Let $x(y)$ be the inverse of $G_K$ on $0\le y\le T=K/\pi$, extended by zero for $y>T$. It is convex and decreasing, with $\int_0^\infty x=K^2/8$ by layer integration of $G_K$. At height $y_j=j-1/4$, $j\ge1$, the admissible angular integers lie in a closed interval of length $2x(y_j)$ when $y_j\le T$, and none occur when $y_j>T$. Thus

$$
N_D(k)\le \sum_{j=1}^{\lfloor T+1/4\rfloor}
\big(1+\lfloor2x(y_j)\rfloor\big).
\tag{2}
$$

**Analytic tail.** For any continuous decreasing convex $x$ with bounded support on the nonnegative half-line,

$$
\int_0^\infty x-\sum_{j\ge1}x(j-1/4)\ge \tfrac14 x(1/8). \tag{3}
$$

For a hinge $x(y)=(a-y)_+$ with $a=n+s$, $n$ a nonnegative integer and $0\le s<1$, the left side is $n/4+s^2/2-(s-3/4)_+$. It is nonnegative and at least $a/4-1/32$, by completing the square separately on the two intervals for $s$. Nonnegative linear combinations suffice for convex decreasing polygonal functions vanishing beyond their last knot, by taking the slope jumps as coefficients. Piecewise linear interpolation and uniform convergence give (3), even for an infinite initial slope.

By (2)–(3) the disk deficit is at least $x(1/8)/2-K/\pi-1/4$. For $K\ge128$, set $v=11/50$. Then
$$
\cos v>39/40,\qquad
\sin v-v\cos v\ge v^3/3-v^5/30>\pi/(8K).
$$
The middle estimate follows by integrating $t\sin t$. Since $G_K(K\cos v)=K(\sin v-v\cos v)/\pi$, we get $x(1/8)>(39/40)K$. Now $39/80-1/\pi-1/512>1/6$. This proves the tail of (1).

**Bounded range certificate.** For $0<K\le128$ the right side of (2) counts exactly the pairs
$$
1\le j\le41,\quad 0\le m\le256,\quad G_K(m/2)\ge j-1/4.
$$
The $m$ here indexes half-integer layers, independently of the magnetic angular label. Both cutoffs follow from $G_K(0)=K/\pi$ and the support bound. For each pair the accompanying `check.py` either rules out occurrence through $128$, or proves that occurrence requires $K>t_{jm}$ for a positive rational $t_{jm}$. Indeed $G_K(z)$ increases with $K$ and
$$
\pi G_t(z)=\max_{0\le w\le\pi/2}(t\sin w-zw)
\le t\sin u-zu+2|t\cos u-z|
$$
for any $u$ in the same interval, by concavity. The code verifies this upper bound is below $\pi(j-1/4)$ at every proposed lower endpoint. Exclusion at $128$ also excludes larger $m$ at the same $j$.

The proposals use floating point. The verification uses integers and rational numbers. Both degree-24 Taylor polynomials have errors bounded by $2^{25}/25!<10^{-16}$, so the allowance $3\cdot128\cdot10^{-16}$ covers both functions. Bounds on $\pi$ follow from Machin's identity and alternating arctangent series. Sort all retained lower endpoints with repetition. If $r$ pairs occur then $K>t_{(r)}$. The script checks at every rank that
$$
t_{(r)}^2/4-\min\{t_{(r)}^2/180,t_{(r)}/6\}>r.
$$
This left side increases with the argument, proving (1). The zero-count case follows immediately. Run `python -B -I check.py` using Python 3 and the standard library. The [recorded output](output.txt) covers 10,537 pairs with 4,054 retained endpoints.

## 2. Lower estimates on the pieces

For every listed piece $U$ of cost $b_U$ we claim
$$
\frac{|U|k^2}{4\pi}-N_U(k)\le b_Uk,\qquad
\frac{|U|}{4\pi}\le\frac{\pi}{16}b_U^2. \tag{4}
$$
The second inequality follows from $(a+b)^2\ge4ab$, $(\theta+2)^2\ge8\theta$, and direct substitution for disks. On simply connected pieces omitting $p$ the potential is a gradient. Multiplication by its smooth unitary gauge identifies the closed Dirichlet forms, even if $p$ lies on the boundary, by first using compactly supported functions.

For a rectangle the ordinary count is the number of positive integer pairs in the closed quarter ellipse with semiaxes $ak/\pi,bk/\pi$. The area with both coordinates at least one is covered by unit squares based at the coordinatewise floors of the points in that area. These floors are admissible integer pairs. The two omitted strips have total area at most $(a+b)k/\pi$.

For circular pieces we need the reverse estimate $\#\{l:j_{\nu,l}\le L\}\ge\lfloor G_L(\nu)\rfloor$ for $\nu\ge0$. For $\nu>0$ and $s>\nu$ put
$$
q=\sqrt{1-\nu^2/s^2},\qquad
t=\int_\nu^s q(u)\,du=\pi G_s(\nu),\qquad
w=q^{1/2}\sqrt{s}\,J_\nu(s).
$$
The Bessel equation gives
$$
w_{tt}+\left(1+\frac{1}{4s^2q^2}+\frac{3(q')^2}{4q^4}
                 -\frac{q''}{2q^3}\right)w=0.
$$
Here primes differentiate in $s$, and $q''<0$. For $\nu=0$ use $q=1$, $t=s$. Sturm comparison with a sine starting at any positive $\varepsilon$ gives a zero in each open interval $(\varepsilon+l\pi,\varepsilon+(l+1)\pi)$, $l=0,1,\ldots$. Sending $\varepsilon$ to zero shows that the $l$-th positive zero occurs by action $l\pi$ for $l\ge1$. This proves the inclusive lower bound including integer thresholds.

With $L=kh$ use the inverse $x$ above for $G_L$. In a sector the angular orders are $m\pi/\theta$, $m\ge1$, by sine separation, with the regular Bessel solution selected by finite energy. At integer layer $j\ge1$ we therefore get at least $\lfloor\theta x(j)/\pi\rfloor$ states. The convex trapezoid estimate $\sum_{j\ge1}x(j)\ge L^2/8-L/2$ and at most $L/\pi$ layers yield
$$
N_U(k)\ge\frac{\theta L^2}{8\pi}-L\left(\frac{\theta}{2\pi}+\frac1\pi\right).
$$
For an ordinary disk the layer count is at least $2\lfloor x(j)\rfloor+1\ge2x(j)-1$ for $j\le L/\pi$, giving $N_U(k)\ge L^2/4-L-L/\pi$. For a disk containing $p$, take an artificial Dirichlet diameter through $p$, use two gauged semicircles and add their lower counts. This proves (4).

## 3. Assembly and scope

Zero extension of the Dirichlet form cores from $\Omega$ and any finite collection of disjoint pieces into $D$ gives a direct sum of trial spaces. The min–max principle and passage to the increasing limit imply $N_\Omega+\sum N_{U_i}\le N_D$. The area assumption avoids assigning zero area to an arbitrary accumulation set. By (4) and $N_{U_i}\ge0$ the total deficit on the pieces is bounded above by
$$
\min\left\{k\sum_i b_i,\ \frac{\pi k^2}{16}\sum_i b_i^2\right\}
\le\min\{K/6,\pi K^2/576\}
\le\min\{K/6,K^2/180\}.
$$
Equation (1) absorbs this deficit strictly.

The centered disk theorem is due to [Filonov et al.](https://arxiv.org/abs/2311.14072). [Li](https://arxiv.org/pdf/2610.27707) treats concentric magnetic annuli and discusses small cubical holes in §7. [Perreault, Theorem 3 and Corollary 2](https://library.arithmoi.org/library/explorations/polya-spherical-shells-two-term/read/3/) gives uniform annulus estimates and a cubical perforation result. The contribution here is the explicit disk reserve (1) paired with lower bounds that allow circular holes away from the center, a hole containing the pole off-center, and mixtures of shapes under one budget. For general domains [Levitin, Polterovich and Speciel](https://arxiv.org/abs/2610.40223) cover orders at least one. The cases of an arbitrary exterior boundary, unrestricted perforations, and an arbitrary pole in a disk remain outside this result.
