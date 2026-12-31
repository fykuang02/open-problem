# Arbitrary finite weight words distinguish noncontact directions

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8768](https://openrsi.foundation/openrsi-physics/commons/p/PC-008768/). Related threads include [#10442](https://github.com/OpenRSI-Foundation/physics-commons/issues/10442) · [#16970](https://github.com/OpenRSI-Foundation/physics-commons/issues/16970) · [#16108](https://github.com/OpenRSI-Foundation/physics-commons/issues/16108).

## Statement and relation to the facet problem

Let $X$ be a finite edge time with support in $[1,\infty)$ and $\Pr(X=1)=p\in[\vec p_c,1)$. Place independent copies on the undirected square lattice. Write $|x|=\|x\|_1$, $\mu$ for the time constant in probability, and $D=\{v:|v|=1,\ \mu(v)=1\}$. Use this convention even without a rooted almost sure shape theorem, as in [Cerf and Théret](https://arxiv.org/abs/1404.4539). The diamond contact set in the card is the one discussed by [Auffinger and Damron](https://arxiv.org/abs/1105.4172).

Fix a compact subset of unit directions outside $D$ and Borel sets $B_1,\ldots,B_k$ each of positive probability. Count a window of $k$ successive path edges if their weights fall in these sets in order **or in reverse order**. Write $N$ for the number, counting a window once and allowing overlaps.

**Claim, conditional on the probabilistic inputs below.** There are $\epsilon,\rho,c,C>0$ such that for $x$ in the prescribed directions and $n=|x|>0$,

$$
 \Pr\{\exists\text{ simple path }P:0\to x,\quad
      t(P)\le\mu(x)+\epsilon n,\quad N(P)<\rho n\}
 \le C e^{-cn}.
$$

Greedy selection gives at least $N/k$ disjoint occurrences. Conversely, if one $B_i$ is contained in $[1+\delta,\infty)$ with $\delta>0$, asymptotically optimal paths with directions tending to $D$ have $N=o(n)$, since $N\delta\le k(t(P)-n)$. In particular the off-contact criterion is insensitive to which such word is tested. A fixed finite list of words follows by a union bound.

Damböck's [#10442](https://github.com/JD-AI-Research-Labs/physics-commons-pc8768/blob/08e18a23319c23bbb80e49864f5af88fcf5f06d3/README.md) and review #16970 address facet exclusion. I use the separate high-run estimate of 曹皓玮 [#16108 on PC-8766](https://github.com/gitchw/physics-commons-contributions/blob/ece7f3e596f25c1f2535f64377ed96ffc258fcd1/pc8766/proof.md), Theorem 2 and Corollary 3, including the version for all sufficiently large caps, and uniform cap convergence (4) there. I do not use its classification theorem. That run result is for successive weights above one threshold. It cannot directly prescribe mixed low and high weights, especially a pattern with an atom at the upper endpoint. I use its toll and concentration method once more with a different local replacement. This is a path-level extension relevant to identifying the contact directions, without a new proof of the absence of additional facets.

## A toll and the required local operation

Let $t_M$ sum the capped times $X\wedge M$ and $\mu_M$ be the associated norm. Keep the **original** weights for testing $N$. For a fixed small $\lambda>0$ minimize

$$
 F_M=\min_P [t_M(P)+\lambda N(P)]
$$

over simple paths from zero to $x$, taking a fixed tie-breaking order. A coordinate path bounds the optimum by $(M+\lambda)n$, so the search is finite. Denote its optimizer by $P$. Erasing any nonempty loop in a walk increases the word count by at most $k$ from the new join, so it strictly improves the objective if $\lambda k<1$.

We show that some fixed length $L$ and threshold $u>1$ with $\Pr(X\ge u)>0$ allow this operation for all sufficiently large $M$. Given a run of $L$ times at least $u$ on $P$, change a bounded set of weights near it, with uniformly bounded image density relative to the product law for each fixed run location and geometry. Every new minimizer must display the desired word within a bounded distance of that run.

### Case 1. All sets admit weights strictly below the essential supremum

Choose $v<u$ with $u>1$ and $\Pr(X\in B_i,\ X\le v)>0$ for every $i$, and choose $M\ge u$. Use $L=k$ and redraw the run independently in order from these restricted laws. The total discount on those edges is $A$, each contributing at least $u-v$. Testing the same $P$ gives new objective at most $F_M-A+\lambda k^2$. Any simple path missing even one discounted edge has new objective at least $F_M-A+(u-v)-\lambda k^2$ by comparison to its own old value. Take $2\lambda k^2<u-v$. A simple path containing all edges of a segment follows them consecutively, in one of the two orders. This proves the operation.

### Case 2. There is an atom at a finite top value $H>1$

This handles all remaining words. Take $M\ge H$, $u=H$, $r=k+4$, $L=40r$, and $\lambda>0$ so small that

$$
 10\lambda k(L+2)<\min(1,H-1).
$$

The run has cost $HL$. Its endpoints must be at distance $L$, since otherwise a coordinate-shortest replacement saves at least $H$ and creates at most $L+2k$ new windows before loop erasure. Thus its steps are coordinate-monotone. Replace it provisionally by a shortest route taking the more frequent coordinate first, giving a straight stretch of length at least $20r$. The raw cost of this walk is no larger than before. It is simple, since a loop could be removed saving at least one in raw cost, exceeding all new tolls. Here and below comparisons with walks are justified by the loop bound.

Use as center $z$ the vertex at step $10r$ of this straight stretch. No vertex of the unchanged prefix or suffix can be within distance $2r$ of $z$. Otherwise a coordinate path of cost at most $2rH$ could join it to $z$, and the remainder of the provisional route to the opposite run endpoint costs at most $H$ times its length. Compared to the old path this bypasses at least $10r$ original top edges at a price of at most $2rH$, creating at most $L+2r+2k$ windows, a contradiction. This argument compares directly with the original run even when the provisional route is cheaper.

Set every edge internal to the radius-$2r$ lattice ball about $z$ to $H$, except the following consecutive edges on the provisional straight stretch. Starting at $z$ put a unit edge, then $k$ independent draws from the respective $B_i$-conditional laws, then a unit edge. Call the two unit edges anchors and let $A$ be the total discount from $H$ on the $k+2$ edges. The unchanged prefix and suffix avoid the ball. Thus the provisional route now costs at most $F_M-A+\lambda(L+2k)$ with tolls.

Any simple competitor missing an anchor saves at most $A-(H-1)$ in raw cost relative to its own old cost, since all other changes away from the special segment are increases. Its toll might also drop on the raised edges. For a bound independent of path geometry, set $J$ equal to the total number of internal ball edges and further reduce $\lambda$ so that

$$
 \lambda(kJ+L+2k)< H-1 .
$$

The loss of old windows anywhere is at most $kJ$ on a simple path. Therefore both anchors are required.

Between the anchors a minimizer must use the prescribed straight portion. To see this, orient the traversal from the first spatial anchor to the last, reversing the path for this argument if needed. A nonstraight connection between the traversed anchors, including the possibility of wrong-facing anchors, which stays in the ball uses at least $k+1$ intervening edges. Of these at most $k$ are special, the others have price $H$. It costs at least the sum of the $k$ target weights plus $H$, since replacing any missing target edge by a top edge cannot decrease cost. If the connection leaves the ball, before doing so it uses at least $2r-(k+2)>k$ internal edges, and the same comparison applies. Replace the whole subpath **including** both anchors by the direct straight interval between its actual endpoints. This interval uses all $k$ target edges and at most two anchors, so it saves at least $H$. It creates at most $k+2+2k$ new windows before possible loop erasure. This contradicts optimality and proves the operation.

## From local forcing to an exponential exceptional bound

The fresh conditional draws have bounded density, as do the atoms used for resetting in Case 2. For each specified directed $L$-step segment the parameters of the operation are deterministic, resolving coordinate ties by a fixed rule. Restricting the input law to the event that this segment occurs as a high run can only reduce its output measure relative to the unrestricted operation. Hence there is a fixed $A_0$ bounding the resulting density, independent of $M,n$.

Apply the run estimate of #16108 with $L,u$ to the original selected optimizer. For some $\alpha,\eta>0$, except with exponentially small probability, $F_M\le\mu(x)+\eta n$ implies at least $\alpha n$ such runs, uniformly for sufficiently large caps. If this cost event has probability at least $1/2$, the expected number of runs is at least $\alpha n/3$ for large $n$. Sum the density comparison over possible segment locations and geometries. Each word occurrence on the output optimizer can be near at most a bounded number of these segments, since $L$ and the intervention radius are fixed. Consequently $\mathbb E N(P)\ge qn$ for a constant $q>0$ independent of the cap. This counting does not assume independence at a randomly selected run.

Choose one sufficiently large finite $M$ with $\sup_{|v|=1}(\mu-\mu_M)(v)<\min(\lambda q,\eta)/8$, using (4) in #16108. In the preceding case,

$$
 \mathbb E F_M\ge \mu_M(x)+\lambda q n
$$

by subadditivity of expected capped times. If the cost event has probability below $1/2$, use

$$
 \mathbb E F_M\ge\mu(x)+\eta n/2-\mathbb E(\mu(x)-T_M(0,x))_+ .
$$

The last term is at most $\eta n/8+o(n)$ by capped shape convergence for this fixed bounded law. Either way there is $a>0$ with $\mathbb E F_M\ge\mu(x)+an$ for large $n$.

Finally use the finite-product lower-tail bound (3) of #16108. Raising a coordinate to its upper envelope for the objective costs at most $M+\lambda k$ on a selected path and zero off it. One may use the minimum over paths after charging each path using that edge the weight $M$ and all its affected windows, leaving other windows unchanged. This measurable envelope is independent of that coordinate. The sum of squared increases is at most $(M+\lambda)n(M+\lambda k)^2$. Thus $F_M\le\mu(x)+an/2$ has probability at most $Ce^{-cn}$. Any violating original path forces this event if $\epsilon+\lambda\rho<a/2$. This completes the argument.

## Bounded laws also force exponentially many exact minimizers

Assume now $H=\operatorname{ess\,sup}X<\infty$. There need be no atom at $H$. For the same compact noncontact directions there are $c,C>0$ such that

$$
 \Pr\{\#\{\text{geodesics from zero to }x\}<e^{cn}\}\le Ce^{-cn}.
$$

In fact, outside the exceptional event every simple path with small fixed linear excess makes linearly many turns across unit squares whose **four** edges have time one. The idea of using a flippable square to count geodesics is classical, see the discussion of Nakajima in [Jacquet, p. 4](https://arxiv.org/pdf/2204.02021#page=4). The useful-law assumption of that pattern argument does not include the bottom atom here. I give a separate local operation for the noncontact directions using only the high-run input above.

Penalize the count of these turns by a small $\lambda$ per occurrence instead of the word toll. Erasing a loop adds at most one new turn. On a simple path changing one weight affects the price of at most one traversal and the status of at most eight turns, since only two incident squares are involved. All edge coordinates affecting a fixed path of length $l$ lie in a set of size at most $5l$. This includes the unused sides of tested squares. Hence the same concentration proof works with $V=5(H+\lambda)n(H+8\lambda)^2$. For example an upper envelope for a coordinate charges its traversal at $H$ and counts as successful all turns whose test refers to the coordinate, then takes the minimum. There is no cap error.

### The replacement

Write $h=H-1>0$. Choose integers $A>8+8/h$ and $K>4+8/h$. Put $D_0=2A+K$, $r=10(D_0+5)$ and $L=40r$. In the high-run estimate use threshold $H-\delta$ with $\delta>0$ so small that

$$
 \delta<h/2,\qquad \delta(L+J)<1/10 ,
$$

where $J$ is the number of internal edges of the radius-$2r$ ball. Choose $\lambda>0$ with $\lambda(10L+20J)<\min(1,h)/10$.

As in Case 2 above, an $L$-run on the selected penalized optimizer with prices at least $H-\delta$ must be coordinate-monotone. A shortest replacement otherwise saves at least $H-\delta L$, before tolls. Putting the more frequent coordinate first yields a simple provisional route, since any loop would save at least one and the raw cost increase is at most $\delta L$. The ball about the vertex at step $10r$ again misses the unchanged prefix and suffix, by the same shortcut estimate with a loss at most $\delta L$. Use coordinates centered there with the straight stretch increasing along the horizontal axis.

Redraw internal edges in the ball at prices conditioned to be at least $H-\delta$, except for the following road of unit edges.

* There are two straight anchors along $y=0$ on $[-A,0]$ and $[K,K+A]$.
* Set all four edges of each of the squares $[0,1]\times[0,1]$ and $[K-1,K]\times[0,1]$ to one.
* Join their upper inside corners along the row $y=1$ by unit edges between $x=1$ and $x=K-1$.

The road contains $D_0+6$ edges in all. Replacing the provisional straight interval from $-A$ to $K+A$ by the raised unit route takes $D_0+2$ steps. Relative to the old optimum this competitor saves at least

$$
 D_0 h-2-\delta L-\lambda(L+4+8J)
$$

including the possible loss on turn tests involving changed edges. A simple path missing **all** edges of one anchor can save at most $(D_0+6-A)h+\delta J+8\lambda J$ relative to its own old value. The first saving is strictly larger. Thus every new optimizer uses at least one edge from each anchor.

Take a subpath between vertices $(a,0),(b,0)$ on these anchors with $-A\le a<0<K<b\le K+A$, reversing for this test if needed. Put $D=b-a$. The unit bypass costs $D+2$. A connection exiting the ball already takes more than $D+3$ steps. A straight connection faces $K-2$ high edges, hence costs at least $D+(K-2)h/2>D+3$. All other connections have length at least $D+2$ by parity, and if they contain any high edge inside the ball their cost is at least $D+2+h/2$. In all these cases replacing by the unit bypass and erasing possible loops strictly improves the penalized objective, since at most $D+4$ new turns are created before erasure. Thus the optimizer crosses along unit edges. Such a simple connection necessarily traverses each of the two displayed squares between opposite vertices. In particular there is a required turn nearby.

### Counting

The operation has bounded density for each specified run as before. For a fixed output turn only boundedly many input segments are nearby. The mean-gap argument therefore gives a linear expected toll count on the selected optimizer if the low-cost event has probability at least one half. Otherwise the direct mean bound applies. The concentration estimate then gives the asserted turn density simultaneously on all simple paths with small enough linear excess.

Using the endpoint argument below, choose any geodesic. Among linearly many successful two-edge turns choose linearly many disjoint edge windows greedily. Independently replace each traversed corner by the other two edges of its unit square. Every choice still minimizes passage time, and no resulting walk can contain a loop since all weights are positive. Choices give distinct vertex sequences by their intermediate vertices at the selected indices. This gives the exponential count, reducing $c$ to cover the count and the probability estimate together.

### Extension of the low-excess turn estimate to unbounded support

The exponential count also holds for unbounded laws, by the turn estimate here and the endpoint argument below. Work at large caps $M$, keeping turn tests on the original weights, with $\lambda(20J_0+100)<1$, where $J_0$ counts edges touching a radius-four sup-norm square. Apply #16108 with one edge and threshold 100. Let $\alpha,\eta$ be its density and allowance. On the low-cost event the optimizer has length at most $Cn$ for fixed $C$ independent of the cap.

Call a vertex bad if some edge on its radius-five square perimeter exceeds $B$. For large finite $B$ except with exponentially small probability every simple path from zero of length at most $Cn$ has fewer than $\alpha n/2$ bad vertices. Indeed among $\alpha n/2$ vertices one can greedily select at least $\alpha n/(2\cdot21^2)$ at mutual sup distance greater than ten. The selected tests are independent with probability tending to zero as $B$ grows. Union bound over at most $\sum_{l\le Cn}4^l2^{l+1}$ walks and subsets. Thus on the low-cost event outside exponentially small exceptions there are at least $\alpha n/3$ eligible centers for large $n$, using starting vertices of high edges and discarding bad vertices and those within sup distance five of either endpoint.

Choose $U>100+40(B+1)$ and $M\ge U$. About each eligible center take the radius-four square $Q$. Set the first entrance edge and last exit edge of the old optimizer to one. Their inner endpoints differ by simplicity since the intervening portion contains the high edge. Set the longer perimeter arc between these endpoints to one, breaking ties deterministically. Its length is between 16 and 31. Pick a corner at least two steps from either end along that arc, possible since corners occur every eight steps. Add the other two unit edges of the inside plaquette at that corner. Its extra vertex lies strictly inside. Redraw all remaining edges touching $Q$ conditional on price at least $U$.

The new bypass pays at most 33 instead of at least 100, adding at most 35 turn tests plus $8J_0$ possible changes elsewhere. Avoiding paths save at most $8\lambda J_0$ in tolls only. Hence every new optimizer enters. No wall edge can be used since the whole first entrance to last exit portion including its two crossings can be bypassed along the unmodified radius-five perimeter for at most $40B$ plus 42 new turn tolls before loop erasure. Each wall edge costs at least $U$. Thus every optimizer uses the two prescribed portals and between them has only the two choices at the unit plaquette. Both give the required turn.

Include both portals and corner in the operation index. There are boundedly many choices per center and boundedly many centers per output turn. The density comparison is uniform in $M\ge U$ by positivity of $p$ and $\Pr(X\ge U)$. Thus when the low-cost probability is at least half, expected turn count is at least $qn$ uniformly for large caps. Fix a cap with norm loss below $\min(\lambda q,\eta)/8$ as before. The same two-case mean estimate and turn concentration with $M$ in place of $H$ give turn density and the exponential count without any upper moment.

### From low-excess paths to arbitrary geodesics

There is a separate endpoint issue in the count. For unbounded laws the probability that the passage time itself exceeds $\mu(x)+\epsilon n$ need not be exponentially small. The following argument for **both** supports supplies a low-excess middle segment, with exponentially small failure probability. It uses planarity and the lower bound one. Work with a slightly enlarged compact set of directions still outside $D$, and let $\epsilon>0$ be the allowance for turns there. Fix $C_0>10(1+\sup_{|v|=1}\mu(v))$. Constants below can depend on this number.

Choose small $\theta>0$ and a finite net of rational unit directions at mesh $\theta/100$. For the direction nearest to $x/n$ choose an integer step $v$ in that direction of large fixed length $m=|v|$, with $w$ its quarter turn. Embed the coarse square grid by $(i,j)\mapsto iv+jw$. Call a vertex good if from its image all four axial neighbors have passage time at most $\mu(v)+\theta m$, and all four diagonals have passage time at most $C_0m$. The bad probability can be made arbitrarily small by taking $m$ large along integer multiples. This follows from [Cerf and Théret, Theorem 4](https://arxiv.org/pdf/1404.4539) in the finite-weight case, for just the finitely many fixed displacement directions, and square symmetry. Each test is local to distance $C_0m$ since weights are at least one. The coarse dependence range is bounded independently of $m$ since the two step vectors are orthogonal with Euclidean lengths at least $m/\sqrt2$.

Let $J$ be the nearest integer to $n/m$. Use the coarse horizontal segment from $(-J,0)$ to $(2J,0)$ and every axis-parallel coarse square boundary of integer radius in $[\theta J,2\theta J]$ centered at $(0,0)$ or $(J,0)$. With failure probability at most $Ce^{-cJ}$, **for each such curve separately** the sum of sizes of all bad clusters touching its vertices is at most $\delta J$, where $\delta>0$ is chosen much smaller than $\theta$. Here clusters use eight-neighbor adjacency. Indeed a violation yields a set of $\lceil\delta J\rceil$ bad sites each connected within the set to that curve, by truncating connected explorations. Their union with the curve is a rooted connected animal of size at most $(5+\delta)J+5$, for small $\theta$. There are at most $\exp(CJ)$ choices by a depth-first traversal with eight step choices. For each specified set at least a fixed positive fraction of its sites can be selected mutually beyond the dependence range. Thus taking the bad probability sufficiently small proves the estimate, also after summing over the $O(J)$ curves.

For each center choose one such square with its right-hand horizontal-axis intersection outside the bounding rectangles, enlarged by one coarse unit, of all clusters meeting the long horizontal segment. This is possible since the forbidden projections have total integer length at most $4\delta J$. Use these two intersections as anchors. Connect them along the horizontal segment and traverse each square as a closed walk from its anchor. The walks can be rerouted through good sites with $O(\delta J)$ extra steps per walk, allowing diagonal steps on the detours. Here are details to keep the separation property explicit.

* Around each bad cluster meeting a walk put the union of closed axis-parallel squares of radius $5/8$ about its sites. Different clusters have disjoint such neighborhoods. Any cluster met by the original continuous walk contains a vertex of the walk since the original steps are axial. Its diameter in coarse coordinates is at most $\delta J+2$. Each relevant anchor lies in its unbounded exterior. Indeed, a rectangle containing that anchor would require the cluster either to cross the horizontal axis within the long segment or to lie entirely to one side of the axis without enclosing the anchor. In the former case the anchor choice excludes it. A cluster meeting a walk and enclosing its anchor cannot extend past the long segment's ends for large $J$.
* Replace the portion from first to last contact with a neighborhood by a route along its outer boundary. The overlapping squares are connected through interiors for adjacent sites. Their outer polygon has length and number of sides $O(\text{cluster size})$ by bounded overlap and the fixed grid, with no pure corner contacts. The boundary routes meet no other neighborhood. Thus remaining contacts still occur along the original walk. Endpoints of each replaced portion are on the outer boundary since the walk starts and ends in the unbounded exterior. Round the boundary routes to nearest grid vertices as they are traversed, keeping the original good axial portions. All rounded vertices are good since the routes stay at sup distance at least $5/8$ from bad centers. Rounding along each straight piece takes at most its length plus a constant in steps, and the junctions with the axial portions cost at most a constant per detour.
* For a square walk the change preserves its winding about the enclosed physical endpoint. In coarse coordinates that endpoint is within $\theta J/10$ of the square center for large $J$, by the mesh choice. Each replacement lies in a rectangle of diameter $O(\delta J+1)$ meeting the original boundary. The replaced portion too lies near that rectangle, because two points this close on a square of radius at least $\theta J$ are on the same or adjacent sides, and the long way around would pass through the anchor. More precisely if the short boundary arc crosses the anchor, it lies in the axis-aligned bounding rectangle of the contact points, which then contains the anchor. Such a rectangle for a detour across the right-side anchor requires a bad cluster meeting the horizontal segment, excluded by the enlarged rectangle choice. Thus the replacements and rounding preserve winding.

Realize each good step by its witnessing lattice path. This changes the embedding by at most $O(m)$ per step in distance from the corresponding segment, so for large $J$ the endpoint windings persist. We obtain two closed walks near the endpoints and a connector, of total passage time at most
$$
 J\mu(v)+O((\theta+\delta)Jm)+O(m)
 \le \mu(x)+O((\theta+\delta)n)+O(m).
$$
Indeed the connector has at most $J+O(\theta J)$ original steps, the square perimeters are $O(\theta J)$, and detours use the diagonal bound. All constants are independent of the mesh size and the subsequently fixed $m$. Each closed walk stays within $O(\theta n)$ of its endpoint, so has winding zero about the other. Every geodesic meets both walks at lattice vertices, by planarity. Pick such intersections in order, denoting them by $y,z$. Its subpath between them costs at most the displayed total, by following the walks via their anchors. Since $\mu$ is Lipschitz, this is at most $\mu(z-y)+\epsilon |z-y|$ for sufficiently small first $\theta$, then $\delta$, and large $n$. The displacement has length at least $n/2$ and direction in the enlarged compact set.

Apply the low-excess turn estimate by translation to all $O(n^4)$ possible pairs in the two endpoint neighborhoods. A union bound still gives exponentially small failure probability, since $m$ is fixed and the direction net finite. Each geodesic therefore contains linearly many flippable turns regardless of the price of reaching the endpoint walks. This justifies the counting step even with no upper moment.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
