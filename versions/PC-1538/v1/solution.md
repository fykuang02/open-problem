# The bulk symbol and an alternative decay proof

For every fixed $0<\beta<\infty$ there are constants $C_\beta,c_\beta>0$ such that every periodic weak subsequential limit in [PC-1538](https://openrsi.foundation/openrsi-physics/commons/p/PC-001538/) satisfies
$$
 |\mathbb E[\sigma_a\sigma_b]|\le C_\beta e^{-c_\beta\operatorname{dist}(a,b)} .
$$
We allow the two side lengths to tend to infinity at arbitrary relative rates. Only temperature enters the constants. Here we give an alternative proof for the coordinate tori. The [main theorem](theorem.md) uses just section 1 below, gives the optimal uniform exponent, and covers skew tori as well. The alternative proof combines a local cancellation in a regularized log determinant with analytic continuation of a high-temperature zero. A separate step is necessary because the four torus Pfaffians can nearly cancel on thin tori.

Use the conventions and finite expansion of [signs.md](signs.md). In particular $x=-\tanh(\beta/2)$ because an equal-spin edge has weight $e^{-\beta}$. Fix a target $x_*\in(-1,0)$ and use $x$ for the variable coupling. We consider distinct sites at plane distance $r$. Use a shortest path and take both torus periods much larger than $r$, with the path well away from the seams. Thus the torus distance is also $r$ and $\chi_s(P)=1$. The case of coincident sites follows by taking $C_\beta\ge1$.

## 1. A gap on the whole coupling segment

Write $K_s$ for the bulk matrix and $K'_s$ for the enlarged one, with signs localized near the path. For Fourier variables $z,w$ on the unit circle the bulk symbol has internal upper entries one, modified by subtracting $x z_i$ in positions $(i,i+3)$ for $i=0,1,2$, where $(z_0,z_1,z_2)=(z,w,w/z)$. In the lower entries start with minus one and add $x/z_i$ at the transpose positions. The twisted modes obey $z^N=(-1)^{s_0},w^M=(-1)^{s_1}$. This follows by extending a vector across the seams with the specified signs and applying the ordinary Fourier basis with these periodic or antiperiodic boundary conditions. The determinant of the six-by-six symbol is
$$
 \begin{split}
 D(z,w;x)&=(1+x^2)^3+8x^3
    -x(1-x^2)^2(z+z^{-1}+w+w^{-1}+w/z+z/w)\\
 &=(1+x)^4(1-x+x^2)-x(1-x^2)^2(1+z+w)(1+z^{-1}+w^{-1}).
 \end{split}                                                     \tag{6}
$$
This is a finite determinant expansion, also checked by the accompanying script. For real $x_*\le x\le0$ the second expression is bounded below by a strictly positive constant. All symbol entries are bounded. Hence there is a complex open neighborhood $U$ of the closed segment and constants $0<m<A$ such that throughout $U$ the singular values of every bulk matrix lie in $[m,A]$. Both bulk and enlarged matrices have norm at most $A$, increasing $A$ if needed, by bounded row and column sums. All these choices are independent of the torus and path. In particular
$$
 R_s(x)=\operatorname{Pf}K'_s(x)/\operatorname{Pf}K_s(x)
$$
is analytic in $U$, with a zero of order at least $r$ at zero by (5).

## 2. A bound independent of the length of the defect path

We prove $|R_s(x)|\le C$ throughout $U$. Take a real smooth function $f$ on $[0,A^2]$ equal to $\log u$ for $u\ge m^2$ and majorizing $\log u$ for $u>0$. For instance smooth the expression by adding a smooth nonnegative term inside the logarithm, positive near zero and vanishing above $m^2$. Put $D_0=K_s^*K_s$ and $D_1=(K'_s)^*K'_s$ using Hermitian adjoints even for complex coupling. By the Pfaffian square identity,
$$
 4\log |R_s|\le \operatorname{Tr} f(D_1)-\operatorname{Tr} f(D_0), \tag{7}
$$
including singular enlarged matrices by convention.

Expand $f$ in Chebyshev polynomials $p_j(u)=T_j(2u/A^2-1)$. The coefficients are $O((1+j)^{-6})$ by six integrations by parts in the Fourier series of $f(A^2(1+\cos\theta)/2)$. Each polynomial has modulus at most one on the spectral interval. For either matrix the contribution of any single diagonal entry of $p_j(D_i)$ has modulus at most one, and depends only on matrix entries within graph distance $2j+2$ of that site.

If $j+1<\min(N,M)/20$, such neighborhoods can be enclosed in embedded rectangular patches with comparable radii in lattice coordinates. Except within $C(j+1)$ of the endpoints, the two matrices on each patch agree up to vertex signs by the face calculation (2)–(3). The diagonal polynomial entries agree there exactly. Only $O((j+1)^2)$ sites and the two extra legs need be counted. For larger $j$ we use the path-supported gauge instead. Only the $(2j+2)$-neighborhood of the path can contribute, containing at most $C(r+1)(j+1)^2\le C'(j+1)^3$ sites even if it wraps around the torus. Thus
$$
 |\operatorname{Tr}p_j(D_1)-\operatorname{Tr}p_j(D_0)|\le C(j+1)^3 .
$$
This proof subtracts the traces before estimating the series. Summation in (7) gives the claimed bound, regardless of aspect ratio.

Choose $h>0$ with all closed disks of radius $4h$ centered on $[x_*,0]$ in $U$. On the disk of radius $h$ at zero, the order of vanishing gives $|R_s|\le C4^{-r}$. In a disk centered at any point of the segment, if the radius-$h$ bound is $C e^{-dr}$, the radius-$2h$ bound is $C e^{-dr/2}$ by the three-circles inequality. This inequality follows by the maximum principle for the log modulus minus the harmonic interpolant linear in the log radius on the annulus. Move the center by at most $h$ at each step. Finitely many steps depending only on $x_*$ give
$$
 |R_s(x_*)|\le C_\beta e^{-c_\beta r}.                           \tag{8}
$$

## 3. Removing twist dependence without an aspect-ratio restriction

All that remains is to pass (8) to the ratio of the two physical polynomials. In this section the coupling is fixed and real, $x=x_*$. Write $P_s=\operatorname{Pf}K_s$. Each $P_s>0$ since it is one at zero and never vanishes on the segment. For clarity take $N\le M$. Interchanging the roles of the two coordinate directions in the estimates below covers the other ordering, since (6) is symmetric in the two variables.

For some $a>0$ depending only on temperature we have
$$
 \begin{split}
 |\log P_{(i,0)}-\log P_{(i,1)}|&\le C NM e^{-aM},\\
 |\log P_{(0,j)}-\log P_{(1,j)}|&\le C NM e^{-aN}.
 \end{split}                                                     \tag{9}
$$
Indeed $\log P_s$ is half the sum of the real logarithm of (6) over twisted modes. The periodic function of the two angles has a bounded analytic extension to a strip of positive width in both variables, since the determinant remains in the right half-plane on a sufficiently narrow strip. Shifting contours gives Fourier coefficients bounded by $C e^{-a(|p|+|q|)}$. Averaging the series over the twisted grid retains only $(p,q)=(kN,lM)$ with multiplier $(-1)^{k s_0+l s_1}$. A change in the second twist requires $l\ne0$ and a change in the first requires $k\ne0$. This proves (9).

For the signed defect ratios an analogous estimate, without volume factor but now with constants allowed to depend on the fixed displacement, holds:
$$
 |R_{(i,0)}-R_{(i,1)}|\le C_P e^{-aM}.                           \tag{10}
$$
To verify it, localize the defect signs as at the end of [signs.md](signs.md), with the same ordering for all twists. Move the two new legs to the end with the same permutation for all twists. The enlarged Pfaffian divided by the bulk Pfaffian is a polynomial in entries of the bulk inverse on a fixed finite set of legs near the path. Its coefficients are independent of the twists. Indeed expand by choosing entries of the local perturbation and entries incident on the new legs. The remaining terms are complementary principal Pfaffians of $K_s$ divided by $\operatorname{Pf}K_s$, equal up to fixed permutation signs to principal Pfaffians of the inverse on the deleted set. This last identity follows by putting the complementary set first, eliminating the off-diagonal block by triangular congruence of determinant one, and using that the inverse restricted to the deleted set is the inverse Schur complement. For an invertible skew block of size $2k$ its inverse Pfaffian is $(-1)^k$ divided by its Pfaffian, by congruence to two-by-two blocks. Singular complementary blocks follow by continuity. The permutations on deleted legs can depend on the ordering and torus size, but the number and absolute sizes of coefficients are bounded for a fixed path.

The bulk inverse entries in this polynomial are grid averages of entries of the inverse symbol times fixed Fourier characters, with lifts chosen away from the seams. These functions are bounded analytic in a common strip by (6). The same grid argument proves (10), narrowing the strip if necessary. No inverse of a defect matrix is used.

Now $P_{10}$ and $P_{11}$ have relative difference $o(1)$. The pair $P_{00},P_{01}$ may be much larger, but by (9)
$$
 \max(P_{00},P_{01})/P_{10}\le
 \exp(C NM e^{-aN}+C NM e^{-aM})=\exp(o(M)).
$$
Hence $|P_{00}-P_{01}|=o(P_{10})$ and by (8)–(10) also
$$
 |P_{00}R_{00}-P_{01}R_{01}|=o(P_{10})
$$
as both lengths grow, **at fixed displacement**. In (4) the denominator is therefore $P_{10}(1+o(1))$. In (5) the absolute numerator is bounded by
$$
 \tfrac12(P_{10}+P_{11})C_\beta e^{-c_\beta r}+o(P_{10}).
$$
The common sign caused by the path gauge has no effect. Taking any periodic subsequential limit first proves the desired bound for each pair, with the same constants from (8) for all displacements and all such limits.
