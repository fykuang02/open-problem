# Sharp order of occupation correlations for reconstructing a central hit

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90132](https://openrsi.foundation/openrsi-physics/commons/p/PC-090132/). Related threads include [#1681](https://github.com/OpenRSI-Foundation/physics-commons/issues/1681) · [#3658](https://github.com/OpenRSI-Foundation/physics-commons/issues/3658).

[Denis Bernard](https://arxiv.org/abs/2612.14802) tests an angular law with occupation data. Passing from occupation to hitting is a separate step. I give a finite-size reconstruction with a relative error uniform even for rare hits. At fixed radius fraction it uses order $L$ correlations for fixed accuracy. A converse for general path laws shows the order cannot be decreased even if **all** correlations of smaller order, anywhere in the domain, are available. The converse compares alternative probability laws on admissible paths of a single common length, allowing even time-indexed monomer data. It does not keep the critical Gibbs weights.

[Yu and Qian](https://github.com/hmyuuu/OP/blob/3e476a37c0404fee4615c364b3d91e87cddcf8be/problems/PC-090132-3d-saw-hitting-probability/proof.md) give uniform hit and avoidance lower bounds of order $\exp(-C\log L\log\log L)$ and critical bridge estimates. Here no such lower bound is needed in the error term. The approximation uses the classical idea of low-degree polynomials for OR (see [de Wolf](https://homepages.cwi.nl/~rdewolf/publ/qc/degreesymmf.pdf)). The shell geometry, relative error and explicit moment-matched path constructions are important for this application.

## A test at criticality

Use the question's two endpoint pairs, ball $D_L$ of radius $R=L+1/2$, critical step weight $z_c$, and set $a=rR$ with $0<r\le1/4$. Define the entering shell
$$
 S=\{v\in\mathbb Z^3:\ a-1\le |v|<a\},\qquad m=|S|.
$$
A path hits precisely when its number $X$ of occupied sites of $S$ is positive, by the unit step constraint. Moreover $1\le m\le C(1+a)^2$. The upper bound follows by taking unit cubes centered at the sites and enlarging the shell by $\sqrt3/2$ on either side.

Let $Z_\theta(t)$ be the same partition sum as in the question with the extra factor $(1+t)^X$. Put
$$
 F_{\theta,j}=[t^j] Z_\theta(t)/Z_\theta(0)
 =\sum_{A\subset S,\ |A|=j}\Pr_\theta(A\text{ all visited}).
$$
For $m>1$, let $T_d$ be the Chebyshev polynomial and expand
$$
 P_d(x)=1-\frac{T_d((m+1-2x)/(m-1))}{T_d((m+1)/(m-1))}
       =\sum_{j=1}^d b_j\binom{x}{j}.
$$
Use $P_d(x)=x$ when $m=1$. Write $U_{\theta,d}=\sum_j b_j F_{\theta,j}$. For each angle,
$$
 |U_{\theta,d}-H_L(\theta,r)|\le 2e^{-2d/\sqrt m}H_L(\theta,r). \tag{1}
$$
Indeed $P_d(0)=0$ exactly. On $[1,m]$ the numerator in the fraction has modulus at most one. In the denominator use $\operatorname{arcosh}((m+1)/(m-1))=2\operatorname{artanh}(1/\sqrt m)\ge2/\sqrt m$. Take expectations. In particular one could use the actual shell size and choose $d=\lceil \sqrt m\log(2/\epsilon)/2\rceil$, or just interpolate exactly if this exceeds $m$.

This gives upper and lower tests for the proposed angular limit using derivatives at **zero shell perturbation**. For clarity take $d=d(L,r,\epsilon)$ as just described and $V_{L,\epsilon}=U_{\pi/2,d}/U_{\pi,d}$. For each fixed $r$,
$$
 \limsup_{L\to\infty}\frac{H_L(\pi/2,r)}{H_L(\pi,r)}
 =\lim_{\epsilon\downarrow0}\limsup_{L\to\infty} V_{L,\epsilon}
$$
and the same holds with both inner operations changed to liminf. The identities hold in the extended nonnegative reals by the factors $(1\pm\epsilon)/(1\mp\epsilon)$ in (1). The denominators are positive for $\epsilon<1$ by paths through zero. Thus equality and finiteness of the two derivative tests for all sufficiently small fixed $r$, followed by their convergence as $r\downarrow0$ to the proposed value, suffice and are necessary. The test involves more than a first-moment ratio.

## An explicit obstruction to lowering the order without Gibbs input

For large $a$, on **each** of the endpoint geometries one can place $M\ge c a^2$ independent binary choices of detour. The path hits if and only if at least one detour is downward. Every site or edge occupancy of the entire walk is an affine function of the bits. All choices give the same length.

Here are coordinates. Put $h=\lceil a\rceil$ and $w=\lfloor a/4\rfloor$. From the north terminal descend to $(0,0,h)$ and go east to $(1,0,h)$. Run a snake through the rows of $[1,w]\times[0,w-1]$ at height $h$, alternating east and west, stepping north one unit in the second coordinate between rows. Use the largest odd number of rows at most $w$ so the last row ends at $x=w$. In each row select disjoint horizontal edges with first-coordinate pairs $(1,2),(3,4),\ldots$. Replace every selected edge with a path going vertically to height zero if the bit is one and to height $2h$ otherwise, crossing there and returning vertically. Either choice has length $2h+1$. Its columns are used by no other detour. In the downward case the two bottom sites are strictly inside the probe.

To finish, continue east to $x=h$, reduce the second coordinate to zero, and descend to height zero for the right exit or $-h$ for the opposite exit. In the first case continue east to the terminal. In the second case reduce the first coordinate to zero and descend to the terminal. These final segments miss the snake except at the joint. Outside the approach and departure axes, the construction lies in the cuboid $[-h,h]^2\times[-h,2h]$, inside $D_L$ since $\sqrt6 h<R$ for large $a$. Without any downward detours every point has norm at least $a$. The paths are simple regardless of the bits. The number of bits is the row count times $\lfloor w/2\rfloor$.

Now let $1\le d$ and $B=\lfloor M/d^2\rfloor\ge 16$. Take nodes
$$
 0,\quad 1,\quad B j^2\quad (1\le j\le d).
$$
Assign signed weights $w_s$ proportional to $\prod_{t\ne s}(s-t)^{-1}$ on these nodes, scaling so $w_0=1$. They annihilate all polynomials of degree at most $d$, by extracting the highest coefficient in Lagrange interpolation. Positive and negative parts have equal mass $T$. Divide each by $T$ to get two laws on the number of downward detours. Given this number take a uniform subset of that size. Every joint occupation probability at up to $d$ prescribed sites or edges agrees under the two laws. Even indicators of site or edge locations at prescribed step indices can be included, because the time slots for each detour remain fixed and thus each individual indicator depends on at most one bit. Indeed on conditioning on $s$ downward detours, each product of $j$ distinct bits has mean $\binom{s}{j}/\binom{M}{j}$, and occupancy is affine.

The negative part has hit probability one. The positive part has hit probability $(T-1)/T\le 8/B$. To see this, $w_1<0$, and for $s=Bj^2$,
$$
 |w_s|=\frac{1}{Bj^2-1}
 \prod_{1\le i\le d,\ i\ne j}\frac{i^2}{|j^2-i^2|}
 =\frac{2(d!)^2}{(Bj^2-1)(d-j)!(d+j)!}\le\frac4{Bj^2}.
$$
Summing gives the claim. In particular orders $d=o(a)$ can miss a diverging factor. This is an information limitation for reconstruction using only those moments and the geometry. It does not rule out a low-order identity specialized to the critical measure, nor does the approximation guarantee well-conditioned numerical coefficients or prove the conjectured limit.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
