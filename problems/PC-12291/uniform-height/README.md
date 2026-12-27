# PC-12291 · A uniform height bound for the strict chromatic disk at every branching factor

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012291/) · [Integer verifier](check.py) · [Output](check_output.txt) · [Record](log.md)

**Computer-assisted partial theorem.** For every integer branching factor $r\ge2$ and every height $1\le n\le36$, each chromatic zero of the complete leaf-joined tree satisfies
$$
 |q-1|<r.
$$
For $r=2,3,4$ the upper height can be replaced by $96,72,64$ respectively. The theorem concerns the entire complex plane. The assertion for unrestricted height is still open here.

The new step is to certify an infinite tail of branching factors at once by controlling a logarithmic derivative in $1/r$. The verification uses integer arithmetic, including at unbounded $r$. It also controls every intermediate denominator, so the proof needs no hypothesis about the orbit in the open parameter disk.

## 1. Scope and comparison

[Royle and Sokal, Appendix B](https://arxiv.org/pdf/1307.1721) give the dynamical representation and Conjecture B.12. [Titov, #8684](https://github.com/OpenRSI-Foundation/physics-commons/issues/8684) proves boundary exclusion and a shrinking exterior bound, and gives [finite certificates](https://github.com/DTitovAI/physics-commons-research/blob/75ad13d9a3037b210b6e58b32f55b2507ea1d4e8/pc-12291-puncture-bound/checks.txt) for 270 branching and height pairs. [Zhang and Cui, #9265](https://github.com/OpenRSI-Foundation/physics-commons/issues/9265) treat a shrinking window near the parabolic point for each fixed branching and sufficiently large heights. Each entry in the table gives the last height of a consecutive range beginning at height one.

| Branching | Titov | [Earlier note](https://github.com/fykuang02/open-problem/tree/a30be852b0e8e7394e9ef87cacd01eda7c6fb433/problems/PC-12291) | Here |
|---|---:|---:|---:|
| 2 | 84 | 64 | 96 |
| 3 | 52 | 48 | 72 |
| 4 | 26 | 40 | 64 |

The last run below covers **all** integers $r\ge5$, with no upper cutoff. I make no priority claim for the algebraic-unit argument or the asymptotic size of the exterior annulus in the earlier note. Neither is needed here.

## 2. Two slit-plane tests

Put $s=q-1$. Fix the color of the vertex obtained by identifying all leaves. Let $A_j,B_j$ count colorings at height $j$ when the root has respectively that same color or one specified different color. The parallel edges at height one give $A_1=0$, $B_1=1$. Independence of the branches with those endpoint colors fixed gives
$$
 A_{j+1}=(sB_j)^r,\qquad B_{j+1}=(A_j+(s-1)B_j)^r.
$$
These are polynomial identities by first counting at integer $q\ge2$. The chromatic polynomial is $(s+1)(A_n+sB_n)$.

For $|s|\ge r$ put $z=r/s$. Write $Y_j=A_j/B_j$ wherever the denominator is nonzero. Starting with $Y_1=0$, form
$$
 F_j=r+zY_j,\qquad D_j=r+z(Y_j-1),\qquad Y_{j+1}=(r/D_j)^r.
$$
We test that $F_j$ avoids $(-\infty,0]$ on $|z|=1$ through the last height and that $D_j$ avoids that ray there through the penultimate height. Inductively $Y_j$ is holomorphic on a neighborhood of the closed disk. Both tested curves have a continuous principal logarithm and hence zero winding about zero. The argument principle gives no zeros of either tested function in the disk, proving the next induction step. For finite $|s|\ge r$, the factors $sD_j/r$ and $sF_j/r$ equal $Y_j+s-1$ and $Y_j+s$, respectively. Thus every required $B_j$ stays nonzero and the final chromatic factor does too. Also $s+1\ne0$ in this region.

## 3. Covering circles and integer ranges

Here and below unscaled formulas describe the integer enclosures in the verifier. Complex centers have both coordinates rounded down to multiples of $1/S$, $S=2^{70}$. Each such rounding moves the value by at most $2/S$. Radii round up. Square roots of integers use the integer floor for lower bounds and the floor plus one for upper bounds.

Conjugation permits the two arcs
$$
 z=\frac{\pm(1-u^2)+2iu}{1+u^2},\qquad 0\le u\le1 .
$$
At depth $j$ each dyadic subinterval has midpoint $(2i+1)/2^{j+1}$. Since the speed is at most two, the rounded midpoint image $Z$ and radius $w=2^{-j}+2/S$ enclose its arc.

Use an integer interval with lower endpoint $l$ and upper endpoint $h$, possibly infinite. The code uses $h=0$ for that case. For finite $h$ the integer $k$ nearest $2lh/(l+h)$ lies in the interval. With $t=1/r$, $t_0=1/k$, round up
$$
 \delta=\max(1/l-1/k,1/k-1/h).
$$
For an unbounded interval take $k=2l$ and $\delta=1/(2l)$ rounded up. Thus $|t-t_0|\le\delta$ even on the unbounded tail. Each failed enclosure triggers a split that bisects the arc or splits the integer range into disjoint consecutive ranges. In the latter case the lower range ends at $\min(k,h-1)$ for finite $h$, or at $k$ for an infinite tail. Only successful cells are discarded. A depth failure aborts the computation.

Suppose $Y_j$ lies in a disk with center $A$ and radius $e$. For each $b=0,1$ enclose $z(Y_j-b)$ about the rounded product $Z(A-b)$ with radius
$$
 E=e+w|A-b|+2/S
$$
rounded outwards, since $|z|=1$. Writing $V$ for this rounded center, the test accepts the factor if $l+\operatorname{Re} V>E$ or $|\operatorname{Im}V|>E$. This is sufficient for all $r\ge l$ in the cell. The next section uses only $b=1$.

## 4. A uniform enclosure of the next iterate

Set $v=z(Y_j-1)$, so $|v-V|\le E$. The next value is $(1+tv)^{-1/t}$. For a singleton integer $r=k\le6$, use an exact Gaussian integer power and rational division at $V$. If $m$ is a positive lower bound on $|k+V|-E$, the derivative bound along the segment gives an output radius
$$
 2/S+E k^{k+1}/m^{k+1}.
$$

In all other cells first compare the exact power at $(t,v)$ with the one at $(t_0,V)$. The variation in the logarithm at fixed $t$ is at most $E/H$ for any positive lower bound
$$
 H\le |1+t_0V|-\delta |V|-E/l,
$$
since the derivative with respect to the complex argument is $-1/(1+tv)$. Continue the logarithm of $1+tv$ along the segment. Exponentiating $-r$ times this logarithm gives the required power independently of the branch since $r$ is integral. For a singleton with $k>6$ we have $\delta=0$. The verifier uses only $H>0$ for this comparison, takes the logarithmic variation in $t$ to be zero and skips the $U<l$ test below.

When $\delta>0$ require an upper bound $U\ge |V|$ with $U<l$. At fixed $V$ use
$$
 -\frac{\log(1+tV)}t=-V\int_0^1(1+utV)^{-1}\,du .
$$
This expression extends continuously to $t=0$. The derivative in $t$ has magnitude at most $U^2/(2(1-U/l)^2)$. Thus the variation of the logarithm in the second step is at most
$$
 \delta\,U^2/(2(1-U/l)^2).
$$
The logarithm along the first segment can always start at this value of the branch at $(t,V)$. If $\delta>0$ and $U<l$ fails, the cell is subdivided. The code rounds lower bounds down and upper bounds up before using them.

For completeness, the center at $t_0$ is obtained by rounding the reciprocal $k/(k+V)$, then rounding each product in binary powering to $k$. Require every rounded result to have at least one coordinate of absolute value at least $1/1024$. The exact operation on its current inputs divided by its rounded result then differs from one by at most $2048/S$, so admits a logarithm of magnitude at most $2048/(S-2048)$ by the power series. Expanding the repeated squarings as a multiplication tree gives $k$ copies of the initial reciprocal and $k-1$ products, counted with multiplicities. Their combined logarithmic error is at most
$$
 (2k-1)\frac{2048}{S-2048}\le\frac{4096k}{S}
$$
whenever $4096k<S$, enforced by the total budget. This argument allows shared roundings in repeated squarings.

Let $P$ be the resulting rounded power and $\rho$ the sum of the rounded bounds for the two variations and the powering error. Require $\rho<1$. The actual iterate equals $P\exp(\xi)$ for some $|\xi|\le\rho$, so a radius $|P|\rho/(1-\rho)$ suffices. Any failed bound, including a radius above 100, triggers subdivision.

## 5. Reproduction

Run `python -I -B -X utf8 check.py` with assertions enabled. Only the standard library is required. Each output row records the accepted cell count, largest arc depth and largest representative $k$ among accepted cells. In the row with infinite upper endpoint, the representative is a center for the estimate in Section 4. The proof covers all integer values in every accepted interval, including its infinite tail. The last row accepts 393,905 cells with maximum arc depth 13 and maximum center 6142. The [recorded output](check_output.txt) is a reproducibility aid. The proof consists of the enclosures above and the exhaustive finite traversal in the verifier.
