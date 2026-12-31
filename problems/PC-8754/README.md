# The anisotropic free-fermion line via an Ising exchange across a radial cut

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8754](https://openrsi.foundation/openrsi-physics/commons/p/PC-008754/). Related threads include [#7803](https://github.com/OpenRSI-Foundation/physics-commons/issues/7803) · [#11360](https://github.com/OpenRSI-Foundation/physics-commons/issues/11360).

**Result.** For all $a,b>0$ and $c=\sqrt{a^2+b^2}$ I obtain the annular estimate (i) for $\omega^+$ under minus boundaries. Thus [the quad reduction of #7803](https://github.com/Schuture/physics-commons-solutions/blob/84669929b54e654f84490c4e09f8960996db6354/swarm/PC-008754/solution.md), Theorem B, gives (ii) with the separation condition of the current question. This proves the requested RSW estimates on an interior anisotropic line, $\Delta=0$. I use neither quarter-turn symmetry nor a positive orientation weight for the Baxter–Kelland–Wu coupling.

The previous parameter curve in #7803 was $c=a+b$. The separation condition is important, see #11360. For the coupling and tube geometry see [Avérous et al., §3](https://arxiv.org/pdf/2610.07454#page=15) and for the anisotropic setting see [Duminil-Copin, Kozlowski, Lammers and Manolescu](https://arxiv.org/abs/2603.06268). All constants below may depend on the two fixed weights. Use the horizontal and vertical directions of the *even* lattice as coordinate axes. Bounded linear distortion is harmless in the buffered constructions.

## 1. Exact no-circuit identity

Start with an axis-aligned square annulus in even lattice coordinates, with full boundary cycles forced open minus. Its radial thickness and inner radius are fixed positive fractions of a scale $m$ in lattice units. Fix the height on the outer boundary and only its class $2\bmod 4$ on the inner boundary as in (i).

Write $\sigma$ for the even sign and $A=\omega^+\cup\omega^-$. For each internal edge let $w$ be $a$ or $b$ according to its direction and $\bar w$ the other. Use the annular spin law in [#7803, §4, Step 1](https://github.com/Schuture/physics-commons-solutions/blob/84669929b54e654f84490c4e09f8960996db6354/swarm/PC-008754/solution.md). Ignoring a configuration-independent factor, the weight is
$$
 2^{k(A)}
 \prod_{e\in A_{\rm int}}2w_e
 \prod_{e\notin A:\ \sigma_i=\sigma_j}(c-w_e)
 \prod_{e\notin A:\ \sigma_i\ne\sigma_j}\bar w_e. \tag{1}
$$
Opening requires equal signs. Here $k$ counts components including isolates, with the two boundary cycles individually connected but **not** identified with each other. To see the formula, the number of assignments of odd spins constant across each closed edge is $2^{k^*}$, where $k^*$ counts dual components in the annulus. Equal even signs permit opening with weight $w$ independently of the odd signs, or closure with weight $c-w$ if the odd pair agrees. Unequal even signs require closure and equal odd signs. The local no-crossing spin constraint gives a height lift, since increments are consistent around each vertex and the period around the boundary is zero. The inner height is not specified separately. Euler gives $k^*=k(A)+|A|-|V|-1$ upon omitting the two exterior faces. This gives (1).

Represent the factor $2^{k(A)}$ by spins $u_i$ constant on open clusters and set $v_i=-\sigma_i u_i$. On each rim $u=v$ with a constant value, summed independently over the two rims. Summing the internal bond states gives edge weights
$$
 c+w,\quad \bar w,\quad c-w
$$
according as zero, one or two of the spins $u,v$ change across that edge. Since $(c+w)(c-w)=\bar w^2$, these are, up to a common factor, the product of two Ising weights with
$$
 e^{2J_e}=(c+w_e)/\bar w_e,\qquad \sinh(2J_e)=w_e/\bar w_e .
$$
The two directions therefore give the critical rectangular Ising model. These are the critical isoradial couplings after a fixed choice of aspect ratio, as the complementary half-angles can be chosen with tangents $a/b,b/a$.

**Exchange.** Cross a simple radial dual cut by exchanging $u,v$ at one end of every crossed interaction. This preserves the local product $uv$ defining $\sigma$. In (1) it leaves closed contributions unchanged and changes open propagation only on a plus edge of the cut, requiring the two $u$ signs to be *opposite*. Boundary edges on the cut are minus and unchanged. Such a signing exists iff no plus cluster contains a cycle crossing the cut an odd number of times. A simple cycle with this property separates the two rims, and any odd closed walk contains such a simple cycle. When consistent there are still exactly $2^{k(A)}$ choices. Consequently
$$
 P(\text{no surrounding plus circuit})=
 \frac{\sum_{\tau}Z^{\rm ex}_\tau}{\sum_\tau Z_\tau^2}, \tag{2}
$$
where $\tau$ specifies the two constant rim signs, $Z_\tau$ is a single Ising partition function, and $Z^{\rm ex}_\tau$ is the two-copy partition function with the exchange. The common edge factors cancel. I make the signing count **before** prescribing $\tau$, since fixing both rim signs could constrain the count.

## 2. Two radial segments

Cut the graph on the horizontal axis into mirror halves. Let $x,y$ be the spin words on the left and right segments of that axis, with rim signs $\tau$ fixed. Sum over the upper half spins to give a positive matrix $T(x,y)$, dividing interactions lying on the axis equally between the halves. Reflection gives the same lower transfer. Thus
$$
 Z_\tau=\|T\|_F^2,\quad P_\tau(x,y)=T(x,y)^2/Z_\tau,\quad
 Z^{\rm ex}_\tau=\operatorname{Tr}[(TT^\top)^2]. \tag{3}
$$
Indeed exchange the copies when joining the lower to the upper half at one radial segment only. The sum then has factors $T(x,y)T(x',y')T(x',y)T(x,y')$. This gluing realizes the cut just next to that segment, since the half interactions along it are invariant under simultaneous copy exchange. The two copies have identical fixed boundary data at the endpoints.

Write $s_i$ for the singular values of $T/\|T\|_F$ in decreasing order. They satisfy $\sum s_i^2=1$. Thus $Z^{\rm ex}_\tau/Z_\tau^2=\sum s_i^4\le s_1^2\le1$. It suffices to bound $s_1$ away from one for $\tau=(+,+)$, since this sign pair maximizes $Z_\tau$ and so has share at least $1/4$ of the denominator. The maximum follows by expanding each ferromagnetic interaction into a constant and a positive equality term. Every compatible bond configuration for any signs remains compatible for all plus.

If $s_1\to1$ along any such sequence then the two radial words in the single plus Ising model approach independence in total variation. Indeed take nonnegative unit maximizing singular vectors $l,r$ (absolute values can only increase the bilinear form). Then
$$
 \|\sqrt{P_\tau}-lr^\top\|_F^2=2(1-s_1).
$$
Cauchy–Schwarz gives total variation convergence to the product with marginals $l^2,r^2$, hence also to the product of the actual marginals. We next rule this out.

## 3. Detecting dependence on the cuts

Take fixed central subsegments $I,J$ of the two cuts, lengths comparable to $m$ and at distance comparable to $m$ from the rims. Under the all-plus single-copy law define
$$
 X=m^{-7/8}\sum_{i\in I}u_i,\qquad Y=m^{-7/8}\sum_{j\in J}u_j .
$$
I claim
$$
 E X^4+E Y^4\le C,\qquad \operatorname{Cov}(X,Y)\ge c_0>0. \tag{4}
$$
Here are the details, using only critical **Ising** inputs. The full-plane two-point function is comparable to $r^{-1/4}$ at distance $r$ by [Chelkak, Izyurov and Mahfouf, Theorem 1.1](https://arxiv.org/pdf/2104.12858#page=4). I use the buffered primal and dual rectangle estimates for critical isoradial FK with $q=2$ of [Duminil-Copin, Li and Manolescu](https://arxiv.org/abs/1711.02338). In particular finitely many fixed-aspect-ratio rectangles with interior buffers give a uniform probability of a prescribed primal circuit or dual circuit in a fixed-shape collar, by positive association. The comparisons below use the FK Markov rule and stochastic monotonicity in the boundary partition.

The wired probability $\pi(r)$ of reaching the boundary from the center of a radius-$r$ square satisfies $\pi(r)\asymp r^{-1/8}$. Indeed full-plane connection of two sites $4r$ apart requires each to reach its radius-$r$ boundary. Successive conditioning with the maximal wired boundary gives upper bound $\pi(r)^2$, hence the lower estimate on $\pi$. Conversely, in each radius-$r$ box require a primal circuit in the annulus with radii $r/2,3r/4$ connected to the center. This has probability at least $c\pi(r)$ by exploring the outermost circuit from outside and using its wired interior. Join the two circuits by a fixed buffered rectangle crossing from inside one small box to inside the other. All three requirements are increasing (use existence of a connected circuit), giving the upper estimate on $\pi$ by comparison with full-plane two-point connectivity. Small rounding changes are harmless by using integer parts and fixed spare margins. The same lower construction works inside any domain containing the buffered route, regardless of its boundary condition.

For four sites on one cut the expectation of their spin product is the probability that every nonboundary cluster contains an even number of the four insertions, with repetitions counted. Thus each site appearing once must connect to the edge of a small box of radius a fixed fraction of the distance to its nearest other insertion. Choose this fraction sufficiently small that boxes are disjoint and inside the annulus. Successive conditioning bounds the product expectation by $C\prod_i d_i^{-1/8}$ with $d_i$ one plus the nearest other distance, using the trivial bound at repetitions and adjacent points. For four independently uniform locations on the segment, $E d_i^{-1/2}\le C m^{-1/2}$ by summing distances. Hölder with four equal exponents proves the fourth moment estimates.

For $i\in I,j\in J$, Edwards–Sokal and FKG give
$$
 \operatorname{Cov}(u_i,u_j)\ \ge\
 P(i,j\text{ in the same cluster disjoint from the wired rims}).
$$
Indeed the remaining term is the covariance of the two indicators of touching the wired boundary. Choose a simply connected corridor from $I$ to $J$ going through the upper half of the ring, with endpoints and connecting route buffered by a fixed fraction of $m$. Enclose it by a slightly larger such corridor still away from the two rims. A dual circuit between the two corridors has uniformly positive probability by buffered RSW (one may use thickened U-shaped polygons). Explore the outermost one. In its free interior the primal point-to-circuit construction just used, with two boxes of radius proportional to $m$ and a bounded chain of overlapping crossing rectangles along the corridor, gives probability at least $c m^{-1/4}$ of connection. The dual circuit keeps this cluster off both rims. This use of conditioning avoids trying to positively associate events of opposite signs. Summing over both segments proves (4).

The two fourth moment bounds give uniform integrability of $XY$ both for the joint and for the product law. Total variation convergence of these two laws would imply vanishing covariance by truncation, contradicting (4). This proves the strict uniform gap needed in (3), and (2) gives a positive lower bound on a surrounding plus circuit in every such symmetric ring for large $m$.

## 4. Local rings to tubes

In a larger annulus take any one of these square rings entirely in the interior. Force its two boundary cycles open minus. This decreasing event has positive probability. By spin FKG for $(\sigma,\omega^+,-\omega^-)$, as in [#7803, Lemma 4.1](https://github.com/Schuture/physics-commons-solutions/blob/84669929b54e654f84490c4e09f8960996db6354/swarm/PC-008754/solution.md), it only lowers the probability of increasing events. The inner ring conditional law has the required minus-rim form. Indeed use (1) and first fix the outside of the ring. The two rim cycles are individually connected. Exterior components can only change their mutual identification. If an extra identification is made, the relative component factor is between $1/2$ and $1$, so the normalized probability of a plus circuit is at least half the isolated estimate. This bounded comparison suffices without any independence between rings.

Here are geometric details to apply this locally. The polygon through the centers of the consecutive boxes of the surrounding tube lies in a corridor of positive clearance proportional to $\eta$ from the complement of the tube, including at turns. Work in the even coordinate axes, after the fixed linear map, reducing the clearance by a fixed factor if necessary. The closed path winds around the hole. Approximate it by a closed grid walk of spacing $3m/2$ lattice steps, taking even $m$ with $m\delta$ a sufficiently small fixed multiple of the clearance. For example follow the cells traversed by each segment on this coarser grid and use adjacent centers, resolving each corner tie by one intermediate step. Translate this grid to lattice vertices. The error is bounded by a fixed multiple of $m\delta$, and the number of steps is bounded in terms of the quality and the linear map. At each center require a plus circuit between square radii $m$ and $\lfloor1.1m\rfloor$ by applying the previous result to precisely that ring. Each ring fits in the tube. By FKG their intersection has probability bounded below uniformly.

Consecutive circuits intersect. Their filled regions overlap since the inner squares overlap, but each excludes the other center. On the planar even lattice there must be a common vertex. Follow the circuits between successive intersections. The resulting closed walk has the same winding as the coarse path, since each section may be contracted through its center inside the outer square and the common point lies in the convex intersection of consecutive squares. A nonzero winding gives a simple surrounding plus circuit. This proves (i), and the cited implication gives (ii). The proof uses the stated quality convention of a closed tube surrounding the inner domain in the annular region, with room for the centerline construction.

I leave the other interior values of $\Delta$ open. Away from the free-fermion relation the two replicas need not decouple, so (3) is not obtained by this calculation.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The program tests particular steps only.
