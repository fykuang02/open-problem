# PC-91038 · Uniform strong-majority stability at one weak bond per period

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091038/). **Partial result.** For every integer $p\ge3$, every fixed $0<a<1$, and **all** ring sizes $n$ divisible by $p$, the balanced placement with exactly $n/p$ weak bonds uniquely minimizes the integrated time up to rotation when $b$ is sufficiently close to one. The threshold below is explicit and independent of the number of periods. I also bound the excess time below by a constant times the density of defective windows, in units of the strong bond factor.

This treats strong-majority cases outside the half-density theorem and the all-composition sufficient test of [Soga, #10129](https://github.com/OpenRSI-Foundation/physics-commons/issues/10129). I use the equilibrium formula and balance argument of [Zhang and Cui, #9268](https://github.com/OpenRSI-Foundation/physics-commons/issues/9268) and the infinite-ray normalization used in [Soga's proof](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91038/solution.md). For the linear spin mode see also [Nacu](https://arxiv.org/abs/math/0305056). This is a bound for integrated equilibrium noise. It does not presume pointwise ordering at every time.

## Normalization and test

Let $p_i=\tanh J_i$, $c(x)=(1+x^2)/(1-x^2)$, $t(x)=(1-x)/(1+x)$ and $P_{i,h}=\prod_{j=0}^{h-1}p_{i+j}$ on the periodic extension. Put
$$
 U_i=1+\sum_{h\ge1}(P_{i,h}+P_{i-h,h}),\quad
 d_i=\frac{c(p_{i-1})+c(p_i)}{2c(b)},\quad G=\sum_i U_i,\qquad
 T=\tau/c(b)=\frac{\sum_i d_i U_i^2}{G}.
$$
The last identity follows from Section 1 of [the proposal note](https://github.com/DelicateNorman/binary-glauber-noise/blob/ec544a0f5862f4f9e46bdfba462e830a74db3ce6/proof.tex), summing geometric turns. A star means evaluation on one periodically repeated cell of one weak and $p-1$ strong bonds, with sums scaled to the stated size. Let
$$
 v=\min_i U_i^*,\quad D=\max_i U_i^*-v,\quad
 g=b^p(1-a/b)^2,\quad
 H=2\sum_{h\ge1}(h+p)a^{\lfloor h/p\rfloor}.
$$
These are one-cell quantities. The test is
$$
 \xi=2v-T^*-\frac{D^2+2DH}{g}>0 . \tag{1}
$$
If $B$ of the $n$ cyclic windows of length $p$ do not contain exactly one weak bond, I obtain
$$
 \frac{\tau-\tau^*}{c(b)}
 \ \ge\ \xi\frac{g B/n}{G^*/n+g B/n}.
$$
In particular the constants require no control on the longest unbroken run of strong bonds.

## First-order gain

The covariance system gives $\sum_i(t(p_{i-1})+t(p_i))U_i=2n$. For example the linear system for $U$ has diagonal $c(p_{i-1})+c(p_i)$, off-diagonal $-2p_i/(1-p_i^2)$ across bond $i$ and right side 2, which follows by inserting the rays. Sum its rows. Since $d_i$ is an affine decreasing function of the adjacent sum of $t$ values,
$$
 \Delta\sum_i d_i U_i=
 \left(1+\frac{(1-c(a)/c(b))t(b)}{t(a)-t(b)}\right)\Delta G\ge\Delta G.
$$
Here $\Delta$ denotes value minus balanced value. Indeed for each $h$ the ray sum is minimized by the balanced word. With $j$ weak bonds a path has weight $b^h(a/b)^j$, convex in the integer count, and the balanced counts bracket the mean. At $h=p$ the mean count is one. Subtract the affine function through the value at one with slope the average of the two neighboring secants. At every integer $j\ne1$ the residual is at least $b^p(1-a/b)^2/2$, by convexity. Including both directions gives
$$
 \Delta G\ge g B.
$$
The case $B=0$ forces period $p$ by subtracting successive counts, hence a rotation.

## Uniform control of the residual cost

Put $E=\sum_i d_i(U_i-v)^2$. I claim
$$
 E-E^*\ge -(D^2+2DH) B . \tag{2}
$$
Average the sum over windows of $p$ consecutive sites, divided by $p$. For a bad window use only nonnegativity. Its balanced comparator costs at most $pD^2$. For a good window with bonds $i,\ldots,i+p-1$, extend those bonds periodically with period $p$ to form its own reference. This rotates the same optimal cell, so the total reference cost on the $p$ sites $i,\ldots,i+p-1$ is always $pE^*/n$. At each of those sites $j$ let $u,d$ be the reference values. Convexity, $u\ge v$ and $d_j\le1$ give
$$
 d_j(U_j-v)^2-d(u-v)^2
 \ge -2D(u-U_j)_+-D^2{\bf1}_{d_j\ne d}.
$$
Only the first site can have an incorrect weight, and only if the start $i-1$ was bad. Thus the bad windows cost at most $E^* B/n$ after averaging, and the incorrect weights cost at most $D^2 B/p$. To get the stated combined $D^2 B$, observe that one of the $p$ reference sites has $u=v$, so $E^*/n\le(1-1/p)D^2$.

For each fixed offset $j-i$ and direction, a length-$h$ path agrees with the reference unless some consecutive length-$p$ window needed to propagate that reference is bad. In detail the equality of counts in two adjacent good windows forces equality of their outgoing and incoming bonds. Forward propagation from start $i$ through $i+h$ covers every forward path from these sites. Backward propagation to $i-h$ covers every backward one. Thus for either direction at most $(h+1)B$ good starts can fail, counting periodic translates with multiplicity if necessary. The positive part of the product deficit is at most the reference product, bounded by $a^{\lfloor h/p\rfloor}$. Sum over all paths, average over offsets, and bound $h+1$ by $h+p$. The total of the positive ray deficits is at most $H B$. This proves (2). Charging only deficits avoids estimating a large response propagated from an unusually long run.

## Completion and range

The sum of $d_i$ is independent of arrangement. Expand at $v$, use the first-order gain and (2), and obtain
$$
 G(T-T^*)\ge(2v-T^*)\Delta G-(D^2+2DH)B\ge \xi\Delta G.
$$
Since $G=G^*+\Delta G$ this proves the bound under (1).

As $b\uparrow1$ each reference ray sum converges by the summable envelope in $H$. At $b=1$ each group of $p$ vertices connected by strong bonds has equal response, with all groups equivalent. More explicitly the bilateral sum gives $v_0=p(1+a)/(1-a)$ by counting the $p$ vertices in each cell with weight $a^{|j|}$ for cell offset $j$. Hence $v\to v_0$, $D\to0$, $T^*\to(1-1/p)v_0$ and $g\to(1-a)^2$. Therefore $\xi\to(1+1/p)v_0>0$. A test independent of $n$ follows even for $p$ arbitrarily large but fixed. The test of #10129 Section 5 fails in this limit at fixed $a>0$ since its left side tends to minus infinity while its right side tends to plus infinity. The present argument still leaves other compositions and intermediate strengths open.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
