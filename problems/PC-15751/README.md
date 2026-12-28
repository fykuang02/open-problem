# Three disks in a rectangle and hard balls in long channels

## Results and dependency

[Physics Commons PC-15751](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15751) asks about hard-wall ergodicity. A new [preprint by Dave Goel, December 26, 2026](https://hexagonmath.org/pdf/2612.08820v1), Definition 1.1 and Theorem 1.2, claims complete hyperbolicity, ergodicity, K-mixing and the Bernoulli property under a geometric hypothesis (H). Its Proposition 1.3 verifies (H) when **every** physical side exceeds $2Nr$. We prove the following sharper geometric tests. All dynamical conclusions here are conditional on that preprint's Theorem 1.2. We have not independently verified its dynamical proof.

Measure length in diameters $2r$ and write $a_s=L_s/(2r)-1>0$ for the available length for centers. Each test applies to arbitrary positive masses.

1. For **three disks** in a rectangle with available lengths $a,b$, (H) holds **if and only if**

   $$
   a>1,\quad b>1,\quad a^2+b^2>4,\qquad
   a,b\notin\{3/2,2\}. \tag{1}
   $$

   Thus in a square the physical side may be anywhere above $2r(1+\sqrt 2)$ except $5r$ and $6r$.
2. For **any $N\ge3$ disks** with $a>N-1$, (H) holds **if and only if**

   $$
   b>1,\qquad b\notin \{k-1:2\le k\le N\}\cup\{k/2:2\le k\le N\}. \tag{2}
   $$

   For example, a physical width $9r/2$ works for every $N$ with length above $2Nr$. The family allows aspect ratios tending to infinity at fixed width.
3. In **any dimension** with $a_1>N-1$, all required interiors are nonempty and connected precisely when $\sum_{s>1}a_s^2>1$. At fixed physical side lengths and $N$, only **finitely many radii** can fail the stress test anywhere in the full family, even without the long-axis assumption. Thus, subject to the stated connectivity inequalities, the preprint would give the dynamical conclusion outside a finite set of radii.

These statements concern the same connected configuration space for labeled balls. They supply additional parameter ranges of the conjecture. They say nothing adverse about ergodicity within an order component below the passing threshold, or at exceptional radii.

## The family and the stress test

Keep any $n$ of the balls, $2\le n\le N$, and replace any subset of the center intervals $[0,a_s]$ by circles of circumference $2a_s$. Use minimum-image distances, with no self-image constraint. Test that the strict configurations (no wall hits and all pair distances above one) are nonempty and connected, and that no feasible configuration supports a nonzero nonnegative equilibrium stress. This means a balancing combination of the inward gradients of active wall and pair inequalities. Each distinct minimizing lift is counted separately. These are just the two parts of (H). Units, gradient normalization and a fixed positive mass metric do not change existence of a dependence. The common translation quotient on periodic axes preserves connectivity of connected spaces. The covectors of the inequalities annihilate those translations, so stress can be tested before quotienting.

In a stress, work on the graph consisting of positive pair coefficients. Wall forces alone cannot balance. A useful elementary observation on a walled coordinate is that if that coordinate varies along an edge of a connected stressed component then the component must touch **both** opposing walls. Indeed, total balance requires equal opposite wall loads. Without any wall load, dot the coordinate force equations with the coordinates and sum. The result is a positive weighted sum of squared edge differences unless every such difference vanishes. The same calculation works on a circle whenever edge differences lift consistently to a line. A nonzero winding along a simple cycle would require at least one circumference in total absolute displacement.

## Three disks, connectivity

If either available width is at most one, even a pair cannot pass in the physical interior and the labels give different orders whenever the space is nonempty. If $a^2+b^2\le4$, three strictly separated centers cannot be collinear, since the extreme centers would be more than two apart. The two signs of the oriented area then separate configurations, or there are none. This proves necessity of the three strict inequalities.

Suppose now all three strict inequalities hold. For paths in walled boxes we may temporarily allow centers to reach walls while keeping all pair distances strictly above one. A compact path has a positive clearance margin. Contract the walled coordinates slightly towards their midpoints and join any original interior endpoints to the contracted ones by short straight segments. This recovers a strict path.

**Both axes walled.** Perturb away coordinate ties. Among three points one is extreme in both coordinates. Reflect the axes if necessary and move this point to the bottom left by decreasing both coordinates. The distances to the others cannot decrease. If the maxima of the two coordinates occur at distinct remaining points, move the rightmost one to the right wall, the highest to the top wall, then slide them to the bottom right and top left respectively. In the last slides they stay more than one from the first corner and their mutual distance increases. If both maxima occur at the same point, move that point to the top right.

With opposite corners occupied, the remaining point can move between any allowed locations. The two closed unit quarter disks excluded at those corners are disjoint by $a^2+b^2>4$. For example, detour around either obstacle along a slightly enlarged quarter circle, with enlargement small enough to keep the circles disjoint, the radii below $a,b$, and the endpoints free. Thus every configuration reaches a placement on three of the four corners. Any occupied corner may exchange with the vacancy. For an adjacent move use the side with the two other centers on the opposite side, and for a diagonal move use the preceding detour. These vacancy exchanges generate all placements of the three labels. The two-disk case also follows by projecting the corner paths after moving two centers to opposite corners by ordered coordinate motions (or directly by varying the difference vector outside the unit disk in $[-a,a]\times[-b,b]$, with convex fibers).

**One axis periodic.** Take horizontal period $2a$. Move the bottom and top centers vertically to the walls. Their heights now differ by $b>1$, so each can move horizontally away from the middle center to its antipode without decreasing its distance from that center. Move the middle center to height $b/2$. Up to horizontal translation, the resulting placement depends only on vertical order. To exchange middle and bottom, first lower the middle to the bottom wall. Move the top center horizontally to the old middle's horizontal position. The old bottom is now antipodal to both and may rise to height $b/2$. Reflection gives the other exchange. For two centers merely maximize their vertical separation, after which all horizontal moves are free.

**Both axes periodic.** The pair space is connected, since in relative coordinates it is a torus minus a closed embedded unit disk. Forget the third center. The fiber at a pair is the complement of their two closed unit disks. We show it is nonempty and connected.

Enlarge the radii to $1+\delta<\min(a,b)$ with $2(1+\delta)<\sqrt{a^2+b^2}$, small enough to keep any specified allowed endpoints outside and avoid tangencies. Each disk embeds. In a lift of the first disk, the second disk can meet it in at most two translates. Indeed the candidate centers all lie within $2(1+\delta)$ of the first center. Their pairwise distances are below $4(1+\delta)$, excluding both diagonal lattice differences and differences of two full periods on either axis. Three distinct translates cannot be pairwise nearest horizontal or vertical neighbors.

With no overlap or one lens the removed set consists of two disjoint disks or a single topological disk. With two lenses it is an annulus. One can see this by gluing the two disks across the two disjoint boundary lenses, first obtaining a disk and then attaching one band in an orientable surface. Its core is essential, since traversing the two lenses along opposite disks gives a lift ending one period away. The complement of such an annulus in a torus is connected (a separating simple closed curve has zero homology). In each case the complement is nonempty, also apparent from the boundary arcs. This proves the fiber claim, using enlargement only to connect given endpoints. Forgetting the third center is an open surjection, since the strict configuration space is open in the product. Connected fibers over the connected base imply connectivity, by projecting any proposed separation.

## Three disks, stresses

Under the strict inequalities all active pair lifts are unique because every period exceeds two. A connected stressed graph is a single edge, a two-edge path, or a triangle. A single edge cannot span a walled width, and a tree lifts consistently on every circle. For a path, every varying walled coordinate must span its full width, necessarily between the path endpoints because each edge has length one and each width exceeds one. Two such coordinates would force endpoint distance above two. Thus a stressed path must be straight along one walled coordinate of width two.

In a triangle no walled coordinate can vary, since every two vertices touch. Without winding on a periodic axis the lifted stress test would force that coordinate constant too. Alternatively, at each vertex the two loaded edges must be opposite after excluding wall forces (a constant wall coordinate carries zero load). The three unit steps therefore trace a straight geodesic of length three. A diagonal winding would have length at least $2\sqrt{a^2+b^2}>4$ and two wraps require length above four. Only a single circumference of length three remains possible.

Conversely, at width two put three centers in a straight row against the opposing walls. At width $3/2$ unfold that axis and put the three centers equally spaced on its circle. Equal contact loads balance in each case. These tests apply to every subfamily size and establish (1).

## Long channels

Suppose $a_1>N-1$. With the long axis walled, put $n$ ordered slots with successive separations above one strictly inside the interval. On a long circle use equally spaced slots (the circumference exceeds $n$). Sort a strict configuration in this coordinate after a small perturbation. Interpolate the positions to the slots in order, using ordered lifts on the circle. Each directed arc between any two centers, or their line separation on an interval, varies linearly to a value above one. It therefore either increases or stays above one. With transverse coordinates fixed this is a strict path. This adapts the slot construction of Goel's Proposition 1.3.

At the slots all transverse moves are free. Two transverse locations of distance above one exist exactly when $\sum_{s>1}a_s^2>1$, using near-opposite ends or antipodes simultaneously on all transverse axes. Move the two neighboring centers to these locations, exchange their axial positions within the intervening gap, then restore their transverse positions. Every other slot remains axially more than one away. This gives all permutations and proves sufficiency. Necessity follows from the two-ball physical order obstruction.

For stresses no component can span the long interval with at most $N-1$ unit steps or wind around the long circle with at most $N$ unit steps. The observation above therefore forces constant longitudinal position within each stressed component. In the plane and with $b>1$, a component on the transverse interval can balance only as a full row of $k$ touching centers from one wall to the other. On a transverse circle, both directions must be occupied by touching neighbors at every loaded vertex, so there is a full ring of $k$ touching centers. Distinct centers exclude multiple windings before return. These give exactly $b=k-1$ or $2b=k$ with $k\le N$. Conversely the corresponding $k$-ball subsystem realizes the stress. This proves (2).

## Finitely many stress radii for any fixed box

Use coordinates $u_i^s$ in unit intervals or unit circles, so that physical center-coordinate differences along a chosen lift are $c_s(r)d_{ij}^s$ where $c_s=L_s-2r$ or $2(L_s-2r)$ and $d_{ij}^s=u_i^s-u_j^s+n_s$. On walled axes $n_s=0$ and on circles it suffices to use $n_s\in\{-1,0,1\}$. Use all these pair constraints

$$
 g_{ij,n}(u,r)=\sum_s c_s(r)^2 (d_{ij}^s)^2-4r^2\ge0.
$$

Take $0<2r<\min_s L_s$. For fixed $r$ the coordinate change is invertible locally and preserves the stress condition. For fixed $u$ every pair constraint has strictly negative $r$ derivative. Wall inequalities in $u$ are independent of $r$. Treat the endpoints of a circle chart as duplicate representatives with no wall.

For each possible support of positive stress coefficients, take the semialgebraic set of $(u,r,\lambda)$ satisfying feasibility, equality on the support, positive coefficients there summing to one and $\sum \lambda_i\nabla_u g_i=0$ (including any loaded wall inequalities among the $g_i$). At least one pair must be loaded. Partition the set into finitely many connected smooth cells by [semialgebraic cell decomposition, Theorem 2.2 here](https://optimization-online.org/wp-content/uploads/2020/04/7726.pdf#page=7), with differentiability class one sufficient. Along any differentiable curve within a cell, differentiate the supported equalities and then take the weighted sum. The coordinate terms cancel, leaving

$$
 r'\sum_i\lambda_i\,\partial_r g_i=0.
$$

The sum is strictly negative, so $r$ is constant on the cell. Finitely many cells, supports, subsystems and unfoldings give the assertion. This includes simultaneous ties of minimizing lifts and handles the changing periods under unfolding. Balanced-contact methods for hard-sphere topology have precedent in [Baryshnikov, Bubenik and Kahle](https://arxiv.org/abs/1108.3061).

## Scope and checks

[Dettmann, Open problem 8](https://arxiv.org/pdf/1402.7010#page=11) asks the hard-box question. [Simányi's two-ball theorem](https://arxiv.org/abs/math/9703213) treats a key special case. Our contribution is the geometric classification and generic-radius test for the hypothesis of the [recent preprint](https://hexagonmath.org/2612.08820v1). Failure of (H) can occur in a subsystem with a periodic axis even when the physical system is regular. No converse about the dynamics follows.

Run `python -B -I -X utf8 check.py` for the [finite checks](check_output.txt) of the discrete moves, contact balances and overlap of the two planar tests. These are diagnostics for an expert-review problem, with no official checker.
