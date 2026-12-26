# PC-3630 · Volume growth for cubic plaquette sectors at zero winding

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003630/) · [Prior contribution #7628](https://github.com/OpenRSI-Foundation/physics-commons/issues/7628) · [Research log](log.md)

**Result 1.** For the ordinary periodic cubic torus of every sufficiently large even side $L$,

$$
2^{L^3/6-O(L^2)} \le N_4(L;\mathbf 0)\le 6^{L^3/2}.
$$

This decides volume versus area growth at zero winding for plaquettes. The lower bound also holds at $(W_x,0,0)$ with any integer $W_x=O(L)$. Each constructed covering is isolated under plaquette flips. Allowing six-edge flips connects all choices for each fixed initial covering, so this construction cannot give the same lower bound at the next cutoff.

**Result 2.** On the saturated facets $\sum_i|W_i|=L^2/2$, for any fixed $\ell\ge6$ there is an exact coefficient formula and a limiting logarithmic rate per area. It can stay positive for arbitrarily large fixed cutoffs. These facets are at fixed flux per area. Result 1 addresses the distinct fixed-winding-per-length regime.

Here $W_i$ counts signed crossings of a coordinate cut by dimers oriented from even to odd parity. Equivalently, sum their signed $i$-steps and divide by $L$, since every plane has balanced parity. We count actual coverings without quotienting translations.

## 1. A plaquette-frozen family with independent six-edge choices

The [earlier construction, §6.1](https://github.com/Schuture/physics-commons-solutions/blob/00f9b175ba1e7067b40b6ad6d3d1d09e0f9531cd/swarm/PC-003630/solution.md) varies entire $x$-lines for an area-order lower bound and asks about volume growth in §8. The key is to correlate the phases of neighboring lines so that local six-edge rearrangements are allowed while all plaquettes stay blocked.

### The initial covering

Use $s=y+z\bmod L$. Take $q$ the largest integer at most $L/3$ congruent to $L$ modulo 4. Thus $q$ is even and $q=L/3-O(1)$. Start at $s_0=0$ and set

$$
s_{j+1}-s_j=2k_j+1,\qquad
k_0=k_1=1+(L-3q)/4,\qquad k_j=1\quad (2\le j<q).
$$

Then $s_q=L$, identifying stripe $q$ with stripe 0. Consecutive stripe parities alternate.

* On $s_j$ cover each $x$-line by positive $x$-edges starting at $x$-coordinate parity $a_j=s_j+\mathbf1_{j\ge q/2}\pmod 2$.
* In each intervening pair of planes $s_j+1+2b,s_j+2+2b$ for $0\le b<k_j$, match every vertex of the first to the second by a positive $y$-edge at even $x$ and a positive $z$-edge at odd $x$.

The second rule is a bijection at each $x$. A stripe has $L$ lines, each with $L/2$ dimers of signed direction $(-1)^{s_j+a_j}$. Dividing the signed step total by $L$, each stripe contributes $(L/2)(-1)^{s_j+a_j}$ to $W_x$, so the two halves cancel. Each intervening pair contributes $(L/2)(-1)^{s_j+1}$ to $W_y$ and the opposite to $W_z$. The sum vanishes since $k_0=k_1$ and the remaining counts are paired. The initial covering has no opposite occupied sides of a square. For $x$-edges this follows from stripe separation, and for the other two axes from alternating $x$ parity and separation of starting planes.

### The local switches

Use every gap with $k_j=1$ and $a_{j+1}\ne a_j$. At least $q-4$ gaps qualify. At every $x$-dimer on stripe $j$ let $B,C$ be its endpoints with respectively even and odd $x$. Write $Y,Z$ for unit vectors in the other directions. Replace the following three old edges by the three new edges independently at each such dimer.

| Old edges | New edges |
|---|---|
| $B,C$ | $B+Y+Z,C+Y+Z$ |
| $B+Z,B+Z+Y$ | $B,B+Z$ |
| $C+Y,C+Y+Z$ | $C,C+Y$ |

The union forms a contractible six-cycle on a unit cube, so each choice preserves winding. For one gap the triples of old edges are disjoint. At even $x$ the three sites in the successive planes are obtained by the translations $0,Z,Y+Z$ of $B$, and at odd $x$ by $0,Y,Y+Z$ of $C$. Distinct gaps use disjoint triples of planes.

Even the union of all possible old and new edges contains no opposite plaquette sides.

* The added $x$-edges in plane $s_j+2$ can neighbor original $x$-edges only in plane $s_{j+1}$. Their starting parities differ by construction. Two planes of added $x$-edges never neighbor.
* Added $y$-edges start in $s_j$ at odd $x$, and original ones in $s_j+1$ start at even $x$. No original $y$-edge starts at $s_j-1$ or in $s_j$. A unit translation in $x$ reverses parity and stays in the same plane. A unit translation in $z$ changes plane and preserves parity. Neither produces another $y$-edge from an added one. The $z$-case interchanges the two parities and axes.

For $L>4$ these plaquettes exhaust four-cycles. Thus all $2^{(q-4)L^2/2}$ choices on any $q-4$ qualifying gaps give distinct isolated vertices. The upper bound uses six choices per even site.

### Nonzero axial winding

To get an integer $W_x=O(L)$, first fix $|W_x|$ individual lines with original sign opposite to the target. There are $qL/2$ lines of either sign, enough for large $L$. Reverse the starting parity on each selected line. The signed step total on a line changes from $\pm L/2$ to $\mp L/2$, so the winding changes by **one** in the desired direction. The $y,z$ dimers are unchanged.

Index each line by $(j,y)$, with $z=s_j-y\bmod L$. Drop the switch based at $(j,y)$ if this line or either of $(j+1,y+1)$ and $(j+1,y+2)$ has changed, using cyclic indices. These two successor lines are precisely the possible neighbors on the next stripe of the translated $x$-edge, reached by a further step in $Z$ or $Y$. No other plaquette can be created by changing the initial $x$-line phases. Each changed line excludes at most its own $L/2$ switches and those at two predecessor locations. This leaves at least $(q-4)L^2/2-3L|W_x|/2=L^3/6-O(L^2)$ independent switches.

## 2. All fixed cutoffs from six upward on the saturated facets

Reflect axes to make $W_i\ge0$ and set $m=L/2$, $p_i=W_i/(mL)$. Then $\sum_i p_i=1$. Every dimer must point in a positive direction, since their signed total saturates the number of dimers. This constraint persists under every allowed local move for $L>\ell$. The pairs of planes $x+y+z=2j,2j+1\bmod L$ form independent honeycomb tori, as in the slab geometry of [Chandgotia, Sheffield and Wolfram, Proposition 4.2.1](https://arxiv.org/html/2304.08468v2). Indeed coordinates $(x,y)$ on the two planes give the three possible offsets $(1,0),(0,1),(0,0)$ on an $L$ by $L$ cell torus. Every alternating cycle connecting two facet coverings stays in one slab, since each of its edges belongs to one of the two coverings.

If the counts in one slab are $Lk_i$, then $k_i$ are nonnegative integers totaling $L$. Integrality follows by summing the offsets of the permutation modulo $L$. Every permitted short cycle preserves them because its displacement is zero in the lift. Define

$$
G_L(X)=\sum_{k_1+k_2+k_3=L} b(k)\prod_{i=1}^3 X_i^{k_i},
\qquad
b(k)=\begin{cases}
1 & \min k_i>0,\\
\binom L{\max k_i} & \min k_i=0 .
\end{cases}
$$

Then

$$
N_\ell(L;W)=[X_1^{W_1} X_2^{W_2} X_3^{W_3}]\, G_L(X)^m .
$$

Here $b(k)$ is the honeycomb sector count of [#7628, §4](https://github.com/OpenRSI-Foundation/physics-commons/issues/7628). For clarity, one proof uses a fractional reference matching assigning edge type $i$ the weight $u_i=k_i/L$. Give each dual edge the orientation with the even site of the crossed edge on its left. For a matching $M$, the increments $M_e-u_i$ define a periodic height. They sum to zero around each site and have zero periods by equal directional totals (parallel dual cuts have equal signed sums, whose average is zero). If all $u_i>0$, all increments are nonzero. For two such heights the difference can be normalized to integer minimum zero. Among faces maximizing the difference choose one maximizing the first height. All neighbors have strictly smaller first height, since their increments have magnitude less than one and the difference changes by an integer. The alternating hexagon flip lowers the first height there by one. Repetition connects the sector. To see existence, give the three oriented dual directions increments $u_i$ modulo one. They sum to zero modulo one around triangles and have integral periods on the $L$-torus. Take representatives in $[0,1)$ and occupy exactly the edges where adding $u_i$ wraps. Each elementary triangle has one wrap and each direction has $Lk_i$ wraps by summation. On the boundary the two remaining types form $L$ disjoint cycles of length $2L$, each with two alternating choices. No local flip changes one of them. A corner gives just one covering.

### Optimizing over the slab fluxes

Take any convergent facet proportions with limit $p$. Write $H(u)=-u\log u-(1-u)\log(1-u)$, continuously at the endpoints. Then

$$
\lim_{L\to\infty}\frac{\log N_\ell}{L^2}
=\tfrac12 H\!\left(\max\{1/2,p_1,p_2,p_3\}\right).
$$

For the upper bound, $F(u)=H(\max\{1/2,u_1,u_2,u_3\})$ is concave by composition of a nonincreasing concave function on $[1/2,1]$ with a convex maximum. Each layer contributes at most $LF(k/L)$ to the log count. Jensen's inequality applies to the $m$ layers. The number of layer-count lists costs only $O(L\log L)$ in the logarithm.

For the reverse bound use the actual proportions at each size. If all $p_i\le1/2$, mix the three edge midpoints of the simplex, putting weight $1-2p_i$ on the midpoint missing $i$. If $p_1>1/2$ after relabeling, mix $(p_1,1-p_1,0)$ and $(p_1,0,1-p_1)$ in proportions $p_2:p_3$ (the corner is immediate). In both cases every supporting point has binary entropy $F(p)$. Round each prescribed layer count down to an integer. For every nonempty group of $n$ layers at a boundary point $(u,1-u,0)$ up to permutation, reserve one layer. The remaining $n-1$ layers require $(n-1)L$ units. The two capacities $\lfloor nLu\rfloor$ and $\lfloor nL(1-u)\rfloor$ sum to at least $nL-1$. Choose the integer total for the first type by rounding $(n-1)Lu$ down or up so that neither capacity is exceeded. Such a rounding exists since the feasible interval has integer endpoints and its distance from the ideal total is less than one. Distribute this total as evenly as possible among the retained layers. The residual nonnegative integer vector fills the remaining bounded number of layers arbitrarily, each totaling $L$. Every retained layer approximates its target to $O(1/L)$ in proportions. The inequality $\log\binom La\ge LH(a/L)-\log(L+1)$ follows by taking the binomial mode at success probability $a/L$. Continuity then gives the lower rate.

## Limits and verification

The large-flux slab decomposition concerns a different sector from zero winding. The zero-winding growth at $\ell\ge6$, the unsaturated general case, and the triangular problem remain open here. See also [Røising and Zhang](https://arxiv.org/abs/2303.04817) for planar move sets. Run `python -B -I -X utf8 check.py` for [the verification](check.py) and [recorded output](check_output.txt). The code tests the union of **all** switch options, so the no-plaquette check simultaneously covers every combination at the tested sizes.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
