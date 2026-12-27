# PC-91035 · Spatial locality of critical drainage flows in every exact optimizer

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091035/). **Partial result.** Write $T_r$ for the trunk (the outlet and all links of load at least $r^2$). For **each site**, the number of steps along its actual route before hitting $T_r$ is at most $6000r$. Thus every link of load $A$ has its entire catchment within distance $6000\sqrt A$ of its tail. The constants are intentionally loose.

For every side-$m$ subsquare $Q$ the local energy below scale $m$ obeys
$$
 \frac1{m^2}\sum_{v_e\in Q,\ A_e<m^2}\sqrt{A_e}\le c\log m+O(1)
$$
with the same leading coefficient as on the full basin. Here $v_e$ is the tail. I also give local bounds on the cumulative count from below and on the count in a fixed ratio band from above. These do not determine the universal pointwise amplitude.

I use the routing reduction and the finite size energy estimate in [Zhang and Cui, #9230](https://github.com/OpenRSI-Foundation/physics-commons/issues/9230), [Sections 1–4](https://github.com/DelicateNorman/river-gap/blob/1e4fc432d880ecad4a66e9044949b78b42823a9b/proof.md). Their global window estimates allow bounded additive excess per site. Below, exact minimization is used at a single location and scale. See also [Colaiori et al.](https://arxiv.org/abs/cond-mat/9610004) for the scaling question and [#8598](https://github.com/OpenRSI-Foundation/physics-commons/issues/8598) for the earlier coefficient problem.

## 1. A covering radius by pooling whole suffixes

Use graph distance unless a norm is specified. Feasible flows can compete with a minimizing tree. Cancel opposing currents and directed cycles, then independently choose one successor at each vertex proportionally to its outgoing flows. In topological order the expected flows are the prescribed ones. Concavity gives a tree at no greater cost. Thus a signed flow costs the sum of square roots of absolute currents, and superposing extra paths costs at most their separate cost.

For $1\le r\le N$ fix a site $v$ at sup-norm distance $D$ from $T_r$. Put $b=\lceil4r\rceil$. Suppose $D>b$. Clip the square of radius $b$ at $v$ to the basin. It contains $M\ge(b+1)^2$ sites and has perimeter at most $8b$. The outlet lies outside. For each source in this rectangle keep its route until just before the first step out. Delete the remaining suffixes. Select one of these $M$ suffixes uniformly and send all $M$ units along it, first gathering the units to its starting point along the perimeter at cost at most $8b\sqrt M$.

On an old link of flow $A$ let $q$ deleted suffixes use it. Ignoring perimeter connections, the new load is $A-q+M$ with probability $q/M$, and $A-q$ otherwise. Its expected cost is at most $\sqrt A$. For $A<r^2$ the saving is at least
$$
 \sqrt A-\sqrt{A-q}-q/\sqrt M\ \ge\ q/(4r).
$$
Each deleted suffix takes at least $D-b$ steps to the trunk, all of them on such links. Optimality forces $M(D-b)/(4r)\le8b\sqrt M$. Hence $D\le b+32r\le37r$, including the trivial case $D\le b$.

## 2. From Euclidean cover to route length

Let $v$ be the tail of a link of load in $[r^2,2r^2)$. Choose $w$ on $T_{\sqrt2r}$ with graph distance at most $74\sqrt2r$ from $v$. If the threshold exceeds the system size, use the outlet, which satisfies this bound. The unique tree path from $v$ to $w$ is in $T_r$. It contains the entire downstream segment from $v$ until first contact with $T_{\sqrt2r}$, since the latter is a connected subtree.

Send a circulation of size $r^2$ around the tree path and a shortest lattice return path, and also try its negative. Even if the paths overlap, one can first price the alteration along the tree path, then bound the extra return path by subadditivity. Average the two costs. On the tree path each link has $A\ge r^2$, so the mean cost cannot increase. For $A/r^2=x\in[1,2]$ it drops by at least
$$
 r\left[\sqrt x-\tfrac12(\sqrt{x+1}+\sqrt{x-1})\right]\ge
 \beta r,\qquad \beta=\sqrt2-(\sqrt3+1)/2.
$$
The bracket decreases by convexity of the derivative of the square root. The return path costs at most $74\sqrt2 r^2$. This bounds the number of links in the band along **any source path** by $Kr$, $K=74\sqrt2/\beta$, since loads increase.

The same band argument holds for $1/\sqrt2<r<1$ because the returned path still joins vertices of $T_r$, and the covering estimate is used at $\sqrt2r$. The bands with lower thresholds $r2^{-j/2}$, $j\ge1$, partition the positive loads below $r^2$. Those ending at or below load one are empty. Summing proves the claimed bound since $K/(\sqrt2-1)<6000$. For a link of load $A$, all links strictly before it have smaller load, giving the catchment assertion.

## 3. Spatial counts and energy

The part of $T_r$ inside a side-$m$ square, with $m/r$ sufficiently large, has at least $c_0m^2/r$ links with tails there for an absolute $c_0>0$. Indeed place centers at spacing $\lceil100r\rceil$ and at least $45r$ from the boundary. Find a trunk vertex within sup distance $37r$ of each. Follow its trunk route for $\lfloor r\rfloor$ steps. The resulting paths are disjoint and stay inside. At most one can terminate early, at the outlet.

In the other direction, for the band $[r^2,2r^2)$ with $1\le r\le m$, the sum of loads over tails in $Q$ is $O(m^2 r)$. Indeed all users lie in the $6000\sqrt2r$ enlargement, and each uses at most $Kr$ band edges. Thus the band count is $O(m^2/r)$ and the band energy is $O(m^2)$. For tails within $10000r$ of the boundary, possible users occupy only $O(mr)$ sites in the enlarged boundary strip, giving energy $O(mr)$. The same estimates hold for the last nonempty band with $r<1$.

To obtain the sharp leading upper coefficient, delete the whole routes of the $m^2$ sources in $Q$. Send them via a translated minimizing tree of side $m$ to a corner, then as a single stream to a uniformly selected source in $Q$ and along that source's old route. The first two operations cost at most $m^2(e_m+2)$. Before adding these connections, every old edge has unchanged mean load and no higher mean cost. For an edge with all users in $Q$, the expected saving equals $\sqrt A-A/m$. It is nonnegative because $A\le m^2$. Consequently the sum of these savings is at most $m^2(e_m+2)$.

Partition $A<m^2$ into the bands of Section 2 with upper physical scale $m$. Outside the indicated boundary strips every user belongs to $Q$. The omitted boundary energies sum to $O(m^2)$ by geometric summation. Also $\sum A/m=O(m^2)$ over all these bands by the load bound. This proves the displayed spatial estimate via $e_m\le c\log m+O(1)$ from Section 3 of the proposal. It leaves unresolved the oscillation of individual thresholds.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
