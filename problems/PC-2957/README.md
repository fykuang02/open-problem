# Macroscopic loops with many boundary contacts at n=2 and in a uniform window near n=1

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-2957](https://openrsi.foundation/openrsi-physics/commons/p/PC-002957/).

Use $x=1$ and the ball $B_{2r}$ of the question, including the perimeter edges. All constants below are independent of the admissible even exterior. The smaller ball can be taken **concentric**. I give two sufficient regimes.

* At $n=2$, allow arbitrarily many boundary contacts, including any number of rays going to infinity. List the occupied exterior edges incident to the domain in cyclic order as ports. Finite exterior arcs pair some of the ports. For any cyclic interval of ports count how many of these pairs have exactly one end in it. Suppose this count is bounded by a fixed $b$ for all intervals. Then there exist $a_b,c_b>0$ such that with probability at least $c_b$ a cycle inside $B_{2r}$ surrounds $B_{\lfloor a_b r\rfloor}$, for all sufficiently large $r$. In particular this covers all-ray exteriors and pairings of adjacent ports. More generally if deleting $u$ pairs from the **count** makes the bound true, the probability is at least $2^{-u}c_b$ with the same radius.
* For every $1<n\le2$, without any condition on the exterior, there exist absolute $a,C>0$ such that the probability of such a cycle around $B_{\lfloor ar\rfloor}$ is at least
$$
 \exp[-C(1+r(n-1)^{4/3})]. \tag{1}
$$
Thus for each fixed $A$ the probability is uniformly positive all the way up to $n=1+A r^{-3/4}$ (within the parameter range). For general fixed $n>1$ this estimate alone deteriorates with size.

The [torus result and planar question](https://arxiv.org/abs/2001.11977) motivate the uniformity in the exterior. The first proof uses [Glazman and Manolescu, Theorem 1.2(iv) and Proposition 1.4](https://arxiv.org/pdf/1810.05592#page=7) for flat boundary data. The second uses near-critical triangular site percolation. Neither proves the full conjecture.

## 1. Orientations with the boundary signs of the rays fixed

The hexagonal lattice is trivalent. A boundary vertex incident to an occupied exterior edge has exactly one such edge, and the interior extension must use exactly one domain edge there. The number of ports is even. Inside, each configuration pairs the ports by disjoint paths in the disk. Outside, they are joined by disjoint arcs or continue along disjoint rays to infinity. Components entirely outside with no ports may be ignored since they do not affect weights. The number of bi-infinite paths through the ball is half the number of rays, hence fixed.

Index the ports cyclically. Each interior pair joins opposite parities by noncrossing. So does every finite exterior pair. Indeed on the exterior side compactified to a disk, one of the two regions cut off by the arc excludes infinity. Its remaining ports pair among themselves. There are an even number there and hence also in the complementary boundary interval.

Assign alternating reference signs to the ports, interpreted as entering or leaving the domain. The preceding parity observation makes these signs consistent with **every** interior pairing and all finite exterior arcs. Orient all bi-infinite paths through the domain by requiring the reference signs at the rays. This determines their directions uniquely. The reason is that along such a path the signs alternate at consecutive ports, exactly as in the reference assignment. Every finite loop meeting the domain may independently receive either orientation. With loop weight two the resulting oriented states, including the fixed rule at the rays, are uniform. In particular this does not impose any pairing preference beyond the loop weight of the question.

In the version with $u$ exceptional pairs ask that their port signs be the reference signs too. Conditional on the unoriented picture this costs a probability of at least $2^{-u}$. Each touched finite cycle has one admissible choice, shared by all its exceptional pairs, and the bi-infinite paths already comply. This event is measurable in the directed port data alone. After this restriction we may condition on any feasible directed port data. Finite arcs carry opposite signs at their two ends. The sum of the signs over any cyclic interval differs from the alternating sum by at most $2b$, since only nonexceptional arcs with exactly one end there can contribute to the difference. Hence the range of the partial sums is at most $K=2b+1$.

## 2. Comparison of the height extensions

Use triangular-lattice sites for the hexagonal faces. Fix a height at one exterior face on the ring of radius $2r+1$. Traverse the ring and integrate the directed flux across its steps, with increments $0,\pm1$. The nonzero increments correspond in order to the ports, with a common sign convention. Indeed consecutive ring faces share a honeycomb edge extending from a boundary vertex and these are all such outwards edges. The signed sum around the ring vanishes. Normalize its minimum to zero, so its maximum is at most $K$.

Conditional on these directed data the interior heights are a **uniform integer 1-Lipschitz extension** of the ring values. To check this, an oriented state gives increments across occupied edges by the side of the arrow, and zero across unused edges. Their sum around every elementary triangle is zero by conservation, so the extension exists and is unique. Conversely any extension gives those arrows. On each triangle the increments are either zero or one of each sign and a zero. Thus there is no branching, and matching the fixed port data suffices. The outer arcs already have consistent directions. Uniformity follows from the oriented count above.

Couple this extension $H$ to a uniform extension $H_0$ with zero ring so that
$$
 H_0\le H\le H_0+K
$$
everywhere. For a proof, couple the single-site resamplings with the same uniforms for the three boundaries $0$, the actual boundary, and $K$. The admissible values are the integer interval from maximum neighbor minus one to minimum neighbor plus one, so quantile updates preserve order and commute with a common shift. The pointwise minimal extensions (maxima of boundary cones) are ordered and the two flat ones are translates. Each chain is irreducible. To decrease an extension toward the pointwise minimum pick a maximum height among the sites above that minimum. A neighbor strictly higher would also be above its own minimum by Lipschitz continuity, a contradiction. Decreasing by one is legal, and the operation can be reversed. Self-transitions are possible, giving the stationary coupling.

## 3. A stack of flat contours protects one loop

The flat law is the independent orientation of the empty-exterior loop model. In the contour convention of Glazman and Manolescu one takes the domain strictly inside the perimeter of $B_{2r+1}$. Its additional edges beyond $B_{2r}$ end at the perimeter or are removed with it and cannot participate in an interior cycle. Equivalently the one extra layer has fixed height zero. This reconciles the two perimeter conventions.

With probability at least $c^{K+1}$ there are $K+1$ nested loops surrounding a centered ball of radius at least $a_b r$ and contained well inside $B_{2r}$. To see this apply Theorem 1.2(iv), (1.1) of that paper at even radius comparable to $r$ and then at successive radii smaller by a factor four (round down to even radii). At each successful stage use the outermost loop contained in the indicated box and surrounding the half-size box. The choice on success is determined by the loop and its exterior, since other loops around the same inner box are nested. The conditional law strictly inside it is again the empty-boundary law by multiplicativity. It contains the next box with room to spare. For fixed $K$, rounding and boundary conventions are absorbed by taking, for example, $a_b=4^{-K-3}$ and large $r$.

After sampling the unoriented picture choose $K+1$ consecutive center-surrounding loops between and including the outer and inner selected ones, taking consecutive loops from the full nesting sequence. They still surround the small ball. Orientations are independent, so with additional probability $2^{-(K+1)}$ all these loops give an inward height increase. Then under $H_0$ the faces adjacent outside the outermost chosen loop have one constant height $t$, and those adjacent inside the innermost one have height $t+K+1$. Constancy on each side follows by following the contour, since the unused third edge at every turn has zero increment. Between successive surrounding loops other components do not separate their facing sides, so the increments add.

Under $H$ the first set is at most $t+K$ and the second at least $t+K+1$. Threshold at $t+K+1$. Fill the entire interior of the innermost loop with the high label and the exterior of the outermost with the low label. The adjacent faces on these respective sides already have these labels. The new interfaces are therefore a subset of the former ones, all inside or along the two guards. On a trivalent lattice they are disjoint cycles, at least one enclosing the filled interior by separation. A threshold interface uses edges of the original $H$ contours, hence its cycle is itself a loop of the model. The bound is uniform in the feasible port data, proving the first claim.

## 4. A scale for arbitrary exteriors

For the second claim forget orientations. Encode occupied edges by changes of a binary face spin, with the exterior fixed by a reference sign. This follows by the same parity integration around triangles, now modulo two. All interior assignments are feasible. Flipping one face switches its six edges. The change in the number of counted components has absolute value at most two. Indeed remove the six edges. The remaining leads at the six vertices number zero, two, four or six. With none, the difference is one. Otherwise each completion pairs the leads and the number of affected components is between one and half the number of leads, even allowing paths to infinity. Other components are unchanged. Consequently either spin value at a site has conditional probability at least
$$
 p=\frac1{1+n^2}
$$
under **any** partial disclosure off that site. This holds even for arbitrary wiring. On any chosen set prescribe one favored sign per site. By sequential sampling the indicators of agreement with those signs dominate independent Bernoulli sites of parameter $p$, also after conditioning on other sites.

Use two disjoint annular frames well inside $B_{2r}$. Prescribe positive signs on the inner frame and negative signs on the outer. If both have circuits of their prescribed signs winding around the center, the same filling argument as in §3 gives an interface cycle surrounding a centered ball of radius $ar$. A triangular circuit is a barrier since any nearest-neighbor path out of its interior must meet it, and a circuit of face centers thus specifies a connected ring of hexagons. The two prescribed-sign circuit events are increasing in the agreement indicators, so it is enough to produce both in independent site percolation.

Here are the percolation inputs and details of the scale. Use [Nolin, RSW estimates and Proposition 32, (7.13)](https://arxiv.org/pdf/0711.4948#page=52) with a fixed small crossing cutoff. The subcritical characteristic length $L(p)$ obeys
$$
 (1/2-p)L(p)^2\pi_4(L(p))\asymp 1
$$
near $1/2$, with alternating four-arm probability $\pi_4$ at criticality, and fixed-aspect open crossings have a uniform positive lower bound up to a fixed sufficiently small fraction of this length. By [Du, Gao, Li and Zhuang, (1.6), Theorem 1.3](https://arxiv.org/pdf/2205.15901#page=4), $\pi_4(R)\asymp R^{-5/4}$. The disk and parallelogram conventions give the same comparison up to constants by nesting comparable balls and fixed-ratio arm extension (Nolin, Proposition 16 and RSW). Thus $L(p)\asymp (n-1)^{-4/3}$ as $n\downarrow1$. No exact amplitude for the characteristic length is required.

For example, in triangular lattice coordinates $(i,j)$ use the two frames
$$
 r/8\le\max(|i|,|j|)\le r/4,\qquad
 r/2\le\max(|i|,|j|)\le 3r/4.
$$
Graph distance is $\max(|i|,|j|,|i+j|)$, so these fit with room to spare and allow $a=1/16$ at large $r$. At $p$ close to $1/2$ choose an integer $s$ equal to the floor of $\min(r,L(p))/200$. Along the midline square in each frame put a necklace of overlapping boxes of width $2s$, with centers on the sides including corners and spacing between $s/2$ and $s$ (round the midline radius to an integer). Require in each box both coordinate crossings. In each overlap require a crossing transverse to the side along which the centers are spaced. One may adjust spacing by a lattice step, allowing $s/3$ as the lower bound. RSW applies to these bounded aspects. The crossing paths connect by planarity. They yield a closed walk visiting the boxes in order, with winding one since each portion stays in its own box and can be deformed there to the corresponding midline segments. Removing excursions gives a surrounding circuit. The number of crossing requests is $O(1+r/L(p))$. Harris's inequality for independent sites gives the desired product lower bound. When $s$ is too small, or $p$ is bounded away from $1/2$, instead require all sites on two individual midline circuits, at cost at most $O(r)$ in the negative logarithm since $p\ge1/5$. This proves (1).

The same estimate holds conditionally on arbitrary face spins off the two frames. For instance, for a fixed $n$ and growing domain it forces an enclosed ball of order $(n-1)^{-4/3}\log r$ somewhere with probability tending to one. Pack disjoint translates of frames at local size $m=\lfloor c(n-1)^{-4/3}\log r\rfloor$ in the bulk. With $c$ small each succeeds conditionally with probability at least $c'/r$, and order $(r/m)^2$ trials suffice. This last conclusion concerns sublinear balls.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
