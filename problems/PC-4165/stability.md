# A necessary stability test for a disjoint loop limit

This section gives a conditional result for the actual infinite-volume measure. It does not assert convergence or a quantitative mixing estimate. The conclusion applies to parallel resampling of entire mesoscopic regions, even when their number diverges.

## Statement

Use the triangular lattice of face centers with nearest-neighbor spacing $a$ and origin at a face center. Give adjacent sites opposite spins exactly when their common honeycomb edge belongs to the loop configuration. Such a spin lift exists since each elementary triangle has two sign changes. Choose the overall sign by a fair coin. Every elementary triangle has both signs. Conversely any spin configuration with this property gives a perfect matching by selecting edges across which the signs agree.

For fixed $0<r<R$, let $E_a$ be the event that a simple circuit of positive sites surrounds the origin, with all its vertices in the closed annulus $r\le |x|\le R$. Use straight edges and require nonzero winding. There is no boundary condition on either circle.

Assume the claimed whole-plane nested $\mathrm{CLE}_4$ limit for macroscopic loops, in the sense of local convergence of finite collections with multiplicity. To specify the input, one can retain loops contained in a fixed large disk above a fixed positive diameter cutoff, away from discontinuities of the cutoffs, and require convergence by matching the loops in the two collections. Uniform convergence of curves modulo reparametrization suffices. For the stability assertion (B1) the following consequences suffice.

* With probability arbitrarily close to one, for a sufficiently large fixed $H$ and then all sufficiently small $a$, there is a finite loop outside $\overline B(0,R+1)$ enclosing that disk and contained in $B(0,H)$.
* In each such bounded window, above any fixed positive diameter threshold, the loops are locally finite in the limit and distinct limiting loops have disjoint compact traces. The limit is scale invariant and countable. Convergence of the matched traces in Hausdorff distance suffices for this second input.

The first property follows by choosing a large surrounding loop of the nested whole-plane ensemble and using stability of its winding number under uniform approximation away from the disk. The second uses the disjointness of $\mathrm{CLE}_4$ loops. A convergence notion which loses duplicate macroscopic loops would need separate justification for the second input.

Take any finite collection of disjoint sets of sites $S_i$, with no neighboring pair in different sets, and with maximum Euclidean diameter $b_a\to0$. The diameter here is in rescaled coordinates. There is no bound on the number of sites in an individual set. Write $\mathcal F$ for the spins off their union and put $p=\mathbb P(E_a\mid\mathcal F)$. Then
$$
 \mathbb E[p(1-p)]\longrightarrow0.                              \tag{B1}
$$
In particular a simultaneous independent conditional redraw of all these blocks changes the event with probability $o(1)$. This includes an independent set of sites, for example a whole color class in the observation window. Any fixed number of successive rounds, possibly with different prescribed blocks, has the same stability property. All estimates are uniform over choices with the given diameter bound.

## Geometric facts

Identify a site with its closed Voronoi hexagon when discussing cell boundaries. Its points are within $a$ of the center. For a nonempty finite connected set of sites $A$, the boundary of the union of its cells is made of disjoint simple honeycomb polygons. At a vertex three cells meet, so the boundary has degree zero or two there. The outer polygon surrounds all the cells of $A$. The exterior cells sharing edges with this polygon have centers forming a closed nearest-neighbor walk after omitting consecutive repetitions. Indeed the exterior cells at successive edges coincide or share a side. If $A$ contains the origin and the exterior cells avoid it, the walk winds once around the origin up to orientation. One can deform each boundary edge through its exterior cell to a route via that cell's center, joining successive centers across their common side. The deformation avoids the origin. Splitting the walk at repeated vertices gives at least one simple circuit with nonzero winding.

Suppose $P$ is a finite connected positive spin cluster. Each connected component $D$ of its site complement has exactly one boundary polygon $L_D$, and these polygons for distinct components are distinct loops of the model. To see this, all edges between $P$ and $D$ have opposite spins across them. The cells on the non-$P$ side of any boundary polygon are connected along it, hence belong to one $D$. Each inner polygon bounds one hole and the outer polygon borders the unbounded component. In detail, a path of cells in $P$ cannot cross a boundary polygon, so all of $P$ lies on the same side of each one. The entire other side contains no cells of $P$ and is connected by cell adjacency, by perturbing paths off lattice vertices. This proves the assertion. Each polygon is a whole loop because the loop degree is two.

Write $I_t=\{x:|x|\le t\}$. This is connected, since every nonzero lattice point has a neighbor strictly closer to the origin. For a finite set $U$ include every complementary component touching it or one neighbor layer, by setting
$$
 A_P(U)= U\ \cup\!\!\!\bigcup_{\operatorname{dist}_{\rm gr}(D,U)\le1}D ,
$$
where $\operatorname{dist}_{\rm gr}$ is distance in lattice edges. For connected $U$ this is connected. Every exterior neighbor of $A_P(U)$ belongs to $P$. Indeed any neighbor outside $P$ either touches $U$ or is connected to an included component. Whenever $A_P(U)$ is finite and contains a disk about zero, the preceding walk construction gives a positive circuit among its exterior neighbors.

## Arbitrarily many separated witnesses

For every fixed integer $k\ge2$, we prove that, except with probability $o(1)$, whenever $E_a$ occurs it has **$k$** positive circuit witnesses at mutual Euclidean distance greater than $b_a$ between their vertex sets. Put $m=\lceil 2b_a/a\rceil+4$ and let $U^{+m}$ denote the sites at graph distance at most $m$ from $U$. Thus $ma\to0$.

Work on the surrounding-loop event of the first input. Let $C$ be any witnessing circuit and $P$ its positive cluster. A path of like spins cannot cross the surrounding loop, so $P$ is finite and all its boundary loops are in a fixed slightly larger window. Define successively
$$
 A_1=A_P(I_r),\qquad A_{j+1}=A_P(A_j^{+m}),\qquad 1\le j<k.
$$
If all these sets stay in $I_{R-2a}$, their respective exterior neighbors provide the desired circuits. Their vertices have radii greater than $r$ and at most $R$. Circuit $j$ is within one edge of $A_j$ and every later circuit lies outside its $m$-layer enlargement. Graph distance $l$ implies Euclidean distance at least $\sqrt3\,al/2$ on this lattice, giving the claimed separation.

Here is the probabilistic control of possible failures, including those close to the two circles. Fix a small $\varepsilon<\min(r,R-r)/10$. Discard configurations with a window loop of diameter at least
$$
 c=\tfrac14\min(r,R-r)
$$
whose minimum radius is within $4\varepsilon$ of $r$ or whose maximum radius is within $4\varepsilon$ of $R$. The upper limit of the probability of this discarded event tends to zero with $\varepsilon$. Indeed the limiting countable scale-invariant collection almost surely has no positive prescribed extremal radius. This follows by integrating the indicator over a continuous random dilation and using invariance. Above any fixed smaller diameter cutoff the matched finite collections therefore give the assertion by continuity of extrema and a closed-set bound. The same reasoning using disjointness shows that, for each fixed $t>0$, the upper limit of the probability of **distinct** window loops of diameter at least $t$ at mutual distance at most $u$ tends to zero as $u\downarrow0$. The window and diameter cutoffs can be relaxed outward and downward to continuity values throughout.

For clarity we verify that these exclusions are enough. Any component $D$ meeting $I_{r-2a}$ lies strictly inside $C$. All sites in that smaller disk are inside, since the polygonal edges of $C$ have radii at least $r-a$, and no path in $D$ can cross $C$. The centers of such a component thus have radii at most $R$. More generally if a component has a site of radius at most $r+\varepsilon$ and one of radius at least $R-\varepsilon$, it is impossible after the above exclusions for small $a$. Indeed it is either inside or outside $C$. If inside, it is finite, and its boundary polygon has maximum radius in $[R-\varepsilon-a,R+a]$. If outside, its sites have radii at least $r-a$, and its boundary polygon has minimum radius in $[r-2a,r+\varepsilon+a]$. For this last statement a ray from the origin to a closest cell enters the component through its boundary. For a bounded component, both radial extrema needed here follow from the fact that its polygon bounds the union of its cells and the origin is outside those cells in the exterior case. Its diameter is at least $R-r-2\varepsilon$ by the two sites. For an unbounded component the boundary surrounds $C$, so its diameter is at least $2(r-a)$. In all cases the discarded event would occur.

To control chains of components of different sizes, fix an error tolerance $\eta>0$. Starting with $t_0=\varepsilon/(4k)$, choose successively $0<t_{i+1}<t_i/2$ for $0\le i<k$ so that the upper limit of the probability of two distinct window loops of diameters at least $t_i$ within distance $4kt_{i+1}$ is at most $\eta/k$. Discard these events as well.

If some $A_j$ first reaches beyond $I_{R-2a}$, trace the construction back from a violating site to $I_r$. One obtains a chain of at most $k$ distinct complementary components, joined by short lattice walks of total Euclidean length at most $k(m+1)a$, including the initial and final walks. Indeed each step either just enlarges by at most $m$ layers or jumps through one newly added component, reached within $m+1$ edges of the previous set. A repeated component can be shortcut. For small $a$ take the total walk length less than $t_k$. A finite component has site diameter at most that of its boundary polygon. Thus at least one component has boundary diameter at least $t_0$, counting an unbounded component as large since its polygon encloses $C$.

Of the $k$ bands $[t_{i+1},t_i)$ at least one contains no boundary diameter from this chain. Call components above that gap large and those below it small. There cannot be two successive large components in the list with just small ones between. Their boundary polygons would be within $t_k+kt_{i+1}$ of one another, by following the connecting walks between boundary crossings and using the diameter bounds for the intervening components. This violates the exclusion at $t_i$. Consequently the one large component must have sites at radii at most $r+\varepsilon$ and at least $R-\varepsilon$, since all small components and walks combined span less than $\varepsilon/2$ and the last site is beyond $R-2a$. This was already excluded. First taking the upper limit as $a\to0$, then making $\eta$, $\varepsilon$ and the surrounding-loop failure probability arbitrarily small proves the witness claim.

## Conditional product estimate

Given $\mathcal F$, the block configurations are independent. One way to check this directly from the dimer Gibbs law is to condition on all exterior spins. Every finite legal spin completion gives a matching, with differences supported on a finite set of edges. Uniform dimer conditionals and the fair global spin sign give equal weight to all such completions. More explicitly one can first condition on matching edges outside a large disk and the sign at one exterior site, then impose all the other fixed spins. Farther exterior spins are determined by paths outside the disk, and only finitely many further constraints remain. The elementary-triangle constraints involve at most one block each, so the legal completions factor. For singletons the conditional choices are frozen or fair bits.

Two circuits at the stated separation use disjoint sets of random blocks. Given the fixed exterior, the blocks touched by either circuit alone certify $E_a$, even if the same block contains complicated spin patterns. The [van den Berg–Kesten–Reimer inequality](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/abs/proof-of-the-van-den-bergkesten-conjecture/8732DD27B55177AA737CC41A423186F2) for arbitrary events in a finite product space bounds the conditional probability of such disjoint occurrence by $p^2$. No order on block configurations is needed. Subtracting from $\mathbb E p$ and using the witness claim gives (B1). Under independent conditional redrawing the disagreement probability is $2\mathbb E[p(1-p)]$. Each round preserves the law, proving the finite-round assertion by a union bound.

This is a test of the proposed limit. It would suffice to find parallel block resamplings of the stated type with a positive limiting probability of changing one of these circuit events to contradict that limit. We have no such lower bound.

## Overlapping input regions and a nondegenerate test

More generally one can condition on auxiliary information and obtain the spins in the annulus as functions of finitely many independent finite-valued inputs. Suppose each input can influence spins only in a set of diameter at most $b_a$, fixed given the auxiliary information. These sets may overlap. Two separated circuit witnesses still use disjoint sets of inputs, so (B1) holds for the conditional probability given this information. In fact for any fixed $k$ the conditional bound on $k$ separated certificates is $p^k$. Iterate the two-event inequality, since the union of the first $k-1$ certifying sets certifies their disjoint occurrence.

Here is a test with a strictly positive lower bound, using the full curve convergence assumption including winding. For $t>1$ write $q(t)$ for the limiting ensemble's probability of a loop around zero contained in $1\le |x|\le t$. This is continuous by local finiteness of the relevant loops and absence of prescribed extremal radii. It tends to zero at $1$ and to one at infinity by whole-plane nesting. Choose $t$ with $q(t)=1/3$, and take $r=1,R=t$. Write $E_a^-$ for the analogous negative circuit event. Then
$$
 \mathbb P(E_a\cap E_a^-)\ \longrightarrow\ q(t).                \tag{B2}
$$
Indeed a surrounding loop within the annulus tightened by $2a$ gives circuits of both signs. On each side the cells along it have constant sign, since at each turn the two cells on the same side, if distinct, share an edge outside the loop configuration. The walks of centers wind around zero as before. Conversely two opposite circuits are disjoint and nested. The spin cluster of the inner circuit cannot cross the outer one. The cluster's outer boundary therefore surrounds the inner circuit and lies in the annulus relaxed by $2a$, by the cell geometry. Both bounding loop probabilities converge to $q(t)$ by stability of winding off zero, using fixed small margins first. Only loops above a fixed positive diameter enter the comparison.

By sign symmetry, $p_a=\mathbb P(E_a)$ obeys $1/3-o(1)\le p_a\le 2/3+o(1)$. Thus (B1) is nontrivial even for a single prescribed annulus.

## A total variation obstruction for the matching itself

We now use whole-plane nesting around arbitrary deterministic points. Fix a bounded open observation window with nonempty interior. Let $\mu_a$ be the true law of the matching indicators on honeycomb edges contained in the window. Let $\nu_a$ be any law of these indicators produced by finitely many independent finite-valued inputs, each affecting edges only in its own prescribed region of diameter at most $b_a\to0$. There is no auxiliary information here. The regions may overlap. Under the proposed loop convergence,
$$
                   \|\mu_a-\nu_a\|_{\rm TV}\longrightarrow 1,       \tag{B3}
$$
with total variation defined as the supremum over events. The same conclusion holds for spin indicators, since recovering the adjacent matching indicators from spins only enlarges the regions by $O(a)$.

Choose a disk about a fixed interior point strictly inside the window. Use this point as the origin, moving to the nearest lattice center if necessary. This $O(a)$ change has no effect on the convergence assumptions. Fix an outer radius $T$ strictly within the disk. For $0<r<s\le T$ let $U_a(s)$ be the event of a monochromatic circuit of either sign as above at radii $[r,s]$, with $r$ fixed for the moment. Equivalently require a winding circuit of triangular edges all crossed by matching edges. This last formulation defines a local event even on arbitrary outputs of the input map. The positive and negative witness arguments apply to its union under $\mu_a$. For every fixed $k$, except with probability $o(1)$ under the true law, occurrence implies $k$ witnesses whose required matching edges use pairwise disjoint input sets. Indeed apply the separation argument with $b_a+4a$ to account for passing from sites to crossed edges.

We need the following control of the first radius of occurrence.

1. Given $\eta>0$, choose $r$ so small that $\limsup_{a\to0}\mu_a(U_a(T)^c)<\eta$. This follows from a surrounding loop strictly between the radii, as in (B2), using nesting down to arbitrarily small scales.
2. For this fixed $r$, $\lim_{\rho\downarrow0}\limsup_{a\to0}\mu_a(U_a(r+\rho))=0$. Around the deterministic point $(r,0)$ the limit has a surrounding loop in $B((r,0),r/3)$ almost surely. With probability arbitrarily close to one it can be chosen to enclose a fixed small disk around that point, and this transfers to lattice loops by winding stability. A witnessing circuit in the thin annulus must meet that small disk by intersecting the positive horizontal ray. It cannot stay inside the surrounding loop since it winds around zero. Nor can its monochromatic edges cross the loop.
3. For every $s_0>r$ below $T$, one has
$$
 \lim_{\rho\downarrow0}\limsup_{a\to0}\ 
 \sup_{s_0\le s\le T}
 \mu_a\big(U_a(s)\setminus U_a(s-\rho)\big)=0 .
$$
Indeed localize all witnesses by a large surrounding loop as before. For a witness at $s$, use just $A_1$ of its spin cluster. If $A_1$ stays in $I_{s-\rho-2a}$, the exterior neighbors give the smaller witness. Otherwise a complementary component reaches from radius at most $r+a$ to beyond $s-\rho-2a$. As in the radial argument above, either its boundary has minimum radius within $O(a)$ of $r$ or maximum radius within $\rho+O(a)$ of $s$. The boundary diameter is bounded below by a positive constant depending only on $r,s_0$. The bound vanishes uniformly in $s$ by compactness. Otherwise a sequence of offending radii has a subsequence converging to a fixed radius, contradicting the absence of prescribed extrema by the same closed-set argument.

Thus one can fix a finite mesh $r<s_0<\cdots<s_N=T$ for which every deterministic vector of the indicators of $U_a(s_i)$ has upper limiting probability at most $\eta$ under $\mu_a$. Indeed a nondecreasing binary vector is specified by its first success or the lack of one. The three bounds control these possibilities.

Pass to a subsequence on which every $\nu_a(U_a(s_i))$ has a limit $u_i$. If $u_i<1$, the common mass of $\mu_a$ and $\nu_a$ on $U_a(s_i)$ tends to zero. To see this, bound the common mass by the true probability of success without $k$ separated witnesses plus the output probability of $k$ separated witnesses. Its upper limit is at most $u_i^k$ by the iterated product inequality, for every fixed $k$. If $u_i=1$, the common mass on failure tends to zero directly. Here common mass means summing the smaller of the two point probabilities at each outcome. Its total is one minus total variation.

Consequently up to vanishing mass the overlap must lie on the single vector with coordinates $\mathbf1_{\{u_i=1\}}$. Its upper limit is at most $\eta$. This works on a further subsequence of any sequence, and $\eta$ was arbitrary, proving (B3). This argument uses separated circuit witnesses. For comparison, [row.md](row.md) proves a stronger total variation bound on the full marginal unconditionally by line statistics. Consequently (B3) cannot by itself distinguish the two proposed loop laws. The partial resampling statement (B1) is a different test.
