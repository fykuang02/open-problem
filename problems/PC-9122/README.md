# A concentration and dimension theorem for four-arm mass in critical FK-Ising

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-9122](https://openrsi.foundation/openrsi-physics/commons/p/PC-009122/) · Research extension · Pending independent review

## Scope

Work in the critical full-plane square-lattice random-cluster law with $q=2$. Choose a fixed feasible microscopic square of radius $r_0$ and a fixed terminal convention. Write $A_x(R)$ for the alternating four-arm event from that square centered at $x$ to distance $R$ in the sup norm, as in the question. Fix $K=[0,1/4]^2$ and define
$$
 \alpha=35/24,\quad D=2-\alpha=13/24,\qquad
 \mu_R=R^{-D}\sum_{x\in RK\cap\mathbb Z^2}{\bf1}_{A_x(R)}\,\delta_{x/R}.
$$

The one-center asymptotic was addressed by [#10479](https://github.com/OpenRSI-Foundation/physics-commons/issues/10479). I take its [stated fixed-start asymptotic and uniform concentric-square estimate](https://github.com/JD-AI-Research-Labs/physics-commons-pc9122/blob/3587494e37c1687dfe1cba0019c66a35c309a3a5/README.md) as inputs. In fact the proof needs only $\Pr(A_x(R))\sim C(r_0)R^{-\alpha}$ and the upper bound $C(r/R)^\alpha$ on ordinary annuli. I have not independently proved those estimates. For the moment method compare [Kiss, especially remarks (iii), (vi)](https://arxiv.org/abs/1404.2118), which describe random-cluster and multi-arm analogues. The tail power itself is motivated by that work. Here a tree distortion estimate gives a set-sensitive moment inequality and yields simultaneous support, density and dimension statements for **all subsequential limits**.

## Conclusions

The laws of $\mu_R$ are tight. Every subsequential distributional limit $\mu$ has mean measure $C(r_0){\bf1}_K\,dx$ and is nonzero with positive probability. For squares $Q$ of side $a\le1$,
$$
 \Pr(\mu(Q)>0)\le C a^\alpha,\qquad
 \mathbb E[\mu(Q)^k]\le C^k(k!)^{\alpha/2}a^{\alpha+Dk}\quad(k\ge1).
 \tag{1}
$$
In particular $\Pr(\mu(Q)>u a^D)\le C a^\alpha \exp(-c u^{2/\alpha})$ for $u\ge1$. On $\{\mu\ne0\}$ almost surely, $S=\operatorname{supp}\mu$ satisfies
$$
 \mathcal H^D(S)<\infty,\qquad
 \mathcal H^g(S)>0,\qquad
 g(r)=r^D(\log\log(1/r))^{\alpha/2}
$$
for the gauge specified near zero. Its Hausdorff and box dimensions are $D$. Simultaneously for every $q\ge0$,
$$
 \lim_{j\to\infty}
 \frac{\log\sum_{Q\in\mathcal D_j:\mu(Q)>0}\mu(Q)^q}{\log 2^{-j}}
 =D(q-1),
 \tag{2}
$$
with $\mathcal D_j$ the half-open dyadic grid. The sum at $q=0$ counts occupied cells. These conclusions concern a measure of macroscopic alternating arms. They do not identify a scaling limit of pivotal points for a specified crossing, prove uniqueness, or identify an exact Hausdorff gauge.

## 1. A product estimate without a factorial penalty

For $k$ centers in $RK$, allowing repetitions, set $d(x,y)=\max(1,\|x-y\|_\infty)$ on distinct labels. Take a minimum spanning tree constructed by Kruskal's algorithm, with edge lengths $h_e$. Then
$$
 \Pr(\cap_i A_{x_i}(R))\le C^k R^{-\alpha}\prod_e h_e^{-\alpha}.
 \tag{3}
$$
Here are details to control the cost for unbalanced mergers. Each leaf $v$ of the binary merge tree has birth $b_v=1$, size bound $D_v=1$. At a merger across length $h$ set $b_v=h$ and $D_v=h+D_l+D_r$ for its two children. This bounds the diameter of the merged set by summing the tree lengths. Let $p_v$ be the parent birth, with $p_{\rm root}=R$. Different incomparable clusters are separated by at least the larger of their two $p_v$'s: no edge leaving a cluster can have length below its next merge.

Fix a sufficiently large constant $M$, also larger than $10(r_0+1)$. If $p_v>M^2 D_v$, require the concentric arm event at any one of the cluster's centers from radius $M D_v$ to $p_v/M$, rounding inward to the annulus. This event is forced by the center's four arms, by restricting the disjoint paths. Its probability is at most $C(D_v/p_v)^\alpha$, allowing rounding. Ignore other nodes and connect retained nodes to their nearest retained ancestors.

To multiply these bounds use [Duminil-Copin and Manolescu, Proposition 2.9 (Mix)](https://arxiv.org/pdf/2011.15090). It gives a constant upper ratio between the joint probability and the product for any event inside a square and another outside a sufficiently large concentric enlargement, also in the full-plane law. The **entire subtree** at a retained node fits in a square of radius $2p_v/M$ around its center. Indeed all descendant centers are within $D_v$ and their outer radii are at most $b_v/M\le D_v/M$. The ancestor annuli and the other child subtrees are all outside the required enlarged square by the diameter and separation bounds and the choice of $M$. Split off the maximal retained subtrees one at a time by (Mix). Within each such subtree, split off each immediate child subtree from the parent annulus and remaining siblings, then recurse. Thus each split costs a constant and no mixing estimate with a conditioned hole is needed. The result is bounded by
$$
 C^k\prod_v\max(1,p_v/D_v)^{-\alpha}.
$$

The product of $p_v/b_v$ over all nodes equals $R\prod_e h_e$. The loss from replacing $p_v/b_v$ by $\max(1,p_v/D_v)$ is $\min(D_v,p_v)/b_v$ at each node. Yet
$$
 D_v/b_v\le3\max(1,D_l/b_v)\max(1,D_r/b_v).
$$
Writing the loss as $(D_v/b_v)/\max(1,D_v/p_v)$, all child factors cancel, leaving at most $3^{k-1}$. This proves (3).

## 2. Paying only for the earlier centers

For **any** ordering let $d_i=\min_{j<i} d(x_i,x_j)$ for $i\ge2$. Then
$$
 \prod_{i=2}^k d_i\le e^{2(k-1)}\prod_e h_e.
 \tag{4}
$$
Indeed at threshold $u\ge1$, the first point and those with $d_i>u$ are pairwise more than $u$ apart. Delete tree edges longer than $u$. In each remaining component of total length $L$, a tour traversing every edge twice visits at most $1+2L/u$ such points by the triangle inequality. Therefore
$$
 \#\{i:d_i>u\}\le\#\{e:h_e>u\}+2u^{-1}\sum_{h_e\le u}h_e.
$$
Integrate against $du/u$ from one to infinity. Each edge contributes exactly two to the integrated error. This proves (4) and avoids summing over labeled trees.

For any nonempty set of $m$ candidate sites $E\subset RK$, write $Y_E=\sum_{x\in E}{\bf1}_{A_x(R)}$. With $i-1$ previous centers fixed, the number of choices having $d_i\le u$ is at most $\min(m,C i u^2)$ for $u\ge1$. Integrate this against $\alpha u^{-1-\alpha}du$, splitting at $\sqrt{m/i}$ if larger than one. The sum of $d_i^{-\alpha}$ is at most $C i^{\alpha/2}m^{1-\alpha/2}$. Summing (3) using (4) from last index to first gives
$$
 \mathbb E Y_E^k\le C^k(k!)^{\alpha/2}R^{-\alpha} m^{1+(k-1)D/2}.
 \tag{5}
$$
This argument makes no connectedness or shape assumption on the sampling set.

## 3. Passage to measures

For $aR\ge1$ take $E=RQ\cap RK\cap\mathbb Z^2$ in (5). After normalization we obtain the moment bound of (1). For small $a$, nonemptiness forces four arms across an annulus around a lattice point nearest the center of $RQ$, from radius $C(aR+r_0+1)$ to $R/2$, whenever these radii are well separated. Indeed disjoint alternating paths from the microscopic start inside the inner square extend beyond the larger square and restrict to alternating crossings. This gives the first bound in (1) for fixed $a$ and large $R$; larger $a$ use the trivial bound.

The mass second-moment bound on the compact domain implies tightness and uniform integrability against continuous tests. Translation invariance and the assumed amplitude identify the mean by Riemann sums. For open squares use lower semicontinuity of mass and the Portmanteau inequality, then enclose closed squares by slightly enlarged ones to conclude (1). Deterministic dyadic boundaries have zero mass almost surely by the mean formula. Optimizing Markov's inequality with $k$ of order $u^{2/\alpha}$ gives the stated tail.

## 4. Geometry

Write $a=2^{-j}$ and use $O(a^{-2})$ cells near $K$. Let $N_j$ count closed cells hitting $S$. Each has positive mass in its open triple dilate, so $\mathbb E N_j\le C a^{-D}$. Fatou yields $\liminf a^D N_j<\infty$ almost surely, hence $\mathcal H^D(S)<\infty$. Markov and summability give $N_j\le j^2 a^{-D}$ eventually almost surely. By the upper tail and a union bound the maximal dyadic mass is eventually at most $A a^D j^{\alpha/2}$ for fixed large $A$.

For the finer almost-everywhere estimate mark a cell if its open fivefold dilate has mass above $u a^D$. Integrating the tail in (1) for that dilate, including the threshold times its exceedance probability, shows the expected total mass of marked cells is at most $C e^{-c u^{2/\alpha}}$ for $u\ge1$, absorbing polynomial factors by decreasing $c$. With $u=A(\log j)^{\alpha/2}$ for $j\ge2$, the sum is finite. Hence almost surely, for $\mu$-almost every point, its cell is unmarked at all sufficiently fine levels. Balls of radius $a$ around that point fit in the fivefold dilate, so $\mu(B(x,r))\le C g(r)$ eventually by dyadic comparison. When total mass is positive one can restrict to a positive-mass set with common starting level; the mass distribution bound gives $\mathcal H^g(S)>0$. This proves the dimension claims, since $g(r)=o(r^{D-\epsilon})$ for every $\epsilon>0$.

Finally, for $q>1$, Jensen gives a lower bound $\mu(K)^q N_j^{1-q}$ on the sum in (2), and $\mu(K)$ times maximal mass to the power $q-1$ bounds it above. For $0\le q<1$ reverse the two bounds, omitting zero cells. These inequalities are simultaneous in $q$ on the same event, and the polynomial factors in $j$ disappear on taking log ratios. The case $q=1$ follows from conservation of total mass.

## Checks and disclosure

Run `python -B check.py`. The standard-library test verifies both tree distortion bounds over all orderings of two small configurations, including repeated sites and tied distances, and on seeded multiscale data. It tests the combinatorial estimates only. See the [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with research, derivation, checks and writing. Grades assigned to earlier work do not apply to this note.
