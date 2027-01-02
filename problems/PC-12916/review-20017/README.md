# Scale-tight distance fields in the sublinear power regime of long-range first-passage percolation

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12916](https://openrsi.foundation/openrsi-physics/commons/p/PC-012916/). Related threads include [#7450](https://github.com/OpenRSI-Foundation/physics-commons/issues/7450).

Use the model in the question, with $\ell^1$ edge length and $c t^s\le F(t)=P(\omega\le t)\le C t^s$ near zero. Allow a mass at infinity. Assume
$$
 \delta=\alpha-2d/s\in(0,1).
$$
Use sup norm for boxes and write $Q_R(z)=\{x:\|x-z\|_\infty\le R\}$, $Q_R=Q_R(0)$. For all $p>0$, uniformly for lattice sites $x\ne y$, I obtain
$$
 E T(x,y)^p \asymp_p \|x-y\|_\infty^{p\delta}.
$$
For all $R\ge1$ and small $\varepsilon>0$,
$$
 P\left(\inf_{x\in Q_R,\ y\notin Q_{2R}}T(x,y)<\varepsilon R^\delta\right)
 \asymp \varepsilon^s. \tag{1}
$$
All implicit constants here may depend on the law, $d,\alpha,s$. In particular $n^{-\delta}T(\lfloor n x\rfloor,\lfloor n y\rfloor)$, with multilinear interpolation from the grid, is tight locally uniformly in $(x,y)$. Every limit is a genuine metric, locally Hölder of any order below $\delta$ and inducing Euclidean topology. No existence of a unique scaling limit is asserted.

**Prior work and scope.** [Yixiong Chen, #7450](https://github.com/OpenRSI-Foundation/physics-commons/issues/7450) established the open-regime transitions without upper-tail assumptions. [Section 5 of his proof](https://github.com/Schuture/physics-commons-solutions/blob/1618fbb5848973655f09360bf5f867c9b1837def/swarm/PC-012916/solution.md#L303) already gives $T(0,\lceil nx\rceil)=O_{\mathbb P}(n^\delta)$ in the regime here, for fixed nonzero $x$, with no exponent loss on that side. His finite-moment statement for fixed endpoints is also prior work. Relative to that analysis I address the matching lower scale, **growth with distance** of all positive moments, the fast-crossing estimate (1) and tightness of the rescaled fields with nondegenerate metric limits.

For the exponential edge law ($s=1$), [Jacob Damböck, #10441 on PC-12913](https://github.com/OpenRSI-Foundation/physics-commons/issues/10441) reports a [stronger convergence statement](https://github.com/JD-AI-Research-Labs/physics-commons-pc12913/blob/8bf2f39e84c0388d3670e8d26ece990a323770b7/README.md#L5-L21). The [multiscale estimates](https://github.com/JD-AI-Research-Labs/physics-commons-pc12913/blob/8bf2f39e84c0388d3670e8d26ece990a323770b7/scales.md) also use bridges and control diameters and fast crossings. His Poisson coupling gives convergence locally uniformly in probability across mesh sizes and convergence in total variation in each fixed nonzero direction. The distinction here is the general power-comparable lower tail, including a possible atom at infinity. Even when $s=1$, this need not be an exponential law. I do not extend his coupling or uniqueness conclusion to this class. I thank [Xiao Huang, #20017](https://github.com/OpenRSI-Foundation/physics-commons/issues/20017) for requesting the explicit comparison.

I use the bridge and annular strategies of Chen and of [Chatterjee and Dey](https://arxiv.org/abs/1309.5757), see also [Chatterjee, Dey and Kim, Theorem 1.4](https://arxiv.org/abs/2612.37068). The two changes below are a fixed scale ratio exploiting strict sublinearity and a backup environment controlling all moments of the cost of failed bridges.

## 1. Fast annuli

Let $p_R$ denote the probability on the left of (1) with $\varepsilon$ held fixed. First work on scales $R=M^j$, with $M$ a large multiple of 12 such that $J=M/12$ satisfies $J-1\ge M^\delta$. At scale one the first edge must start in $Q_1$, so $p_1\le C\varepsilon^s$ by summing the upper tail-at-zero estimate over possible lengths ($\alpha s>d$). We can use $F(t)\le C t^s$ for all positive $t$ by enlarging $C$.

Take $R=Mr$. A crossing of cost below $\varepsilon R^\delta$ containing a jump longer than $r$ in sup norm before or on its first exit from $Q_{2R}$ has probability at most
$$
 C R^d \varepsilon^s R^{\delta s} r^{d-\alpha s}=C_M\varepsilon^s.
$$
Indeed only its initial endpoint must lie in $Q_{2R}$. On the remaining event consider a witnessing path truncated at first exit. Select the first vertex reaching sup radius at least $R+2r+10ir$ for $0\le i<J$. Overshoots are at most $r$. Round each such vertex to a center $z_i\in r\mathbb Z^d$ with rounding distance at most $r/2$. Centers are pairwise more than $6r$ apart, and $\|z_i\|_\infty+2r<2R$. From each selected vertex the path must exit $Q_{2r}(z_i)$, remaining inside $Q_{3r}(z_i)$ through that exit. These pieces are disjoint in time, since the next selected radius has not been reached before this exit.

At least two of the pieces have cost strictly less than $\varepsilon r^\delta$, by $J-1\ge M^\delta$. For any fixed pair of candidate centers more than $6r$ apart the corresponding local events, requiring the witnessing edges to stay in their $3r$ boxes, are independent. The $O_d(M^d)$ possible centers are deterministic before the pair is selected. Union bounding therefore yields
$$
 p_R\le A_M\varepsilon^s+B_M p_r^2 .
$$
Choose $A_M$ also covering the initial bound. For $\varepsilon$ small enough induction gives $p_R\le 2A_M\varepsilon^s$ at every such scale.

For arbitrary $R\ge 4$, take the largest power $r=M^j\le R/4$. Round the initial point to the nearest $r$-grid center. The entire path exits its $2r$ box and the budget is at most $(4M)^\delta\varepsilon r^\delta$. There are at most $C_d(4M)^d$ choices, so the bound extends after adjusting constants. The remaining bounded scales use the first-edge estimate. Conversely consider direct jumps from $Q_R$ to $Q_{4R}\setminus Q_{3R}$. There are at least $cR^{2d}$ independent opportunities with probability at least $c\varepsilon^s R^{-2d}$ each (use half the budget to handle atoms), giving the reverse inequality. A fixed-distance pair at separation $m\ge3$ is controlled by the annulus centered at its first endpoint with $R=m/3$. Smaller separations use the first-edge estimate. This proves all required moment lower bounds.

## 2. Positive moments using a second layer

Realize the original noises as minima of two independent iid families of distribution function $F_*=1-\sqrt{1-F}$, with the remaining mass assigned to infinity. This preserves the two-sided bounds at zero. Reserve the second layer for repairs. Its passage times $T_*$ satisfy
$$
 \|T_*(x,y)\|_p\le C_p\|x-y\|_\infty,\qquad p\ge1 .
$$
For nearest neighbors $a,b$, test paths through $a+j e_1$, $j=2,3,\ldots$, until both noises are at most some fixed $t_0$ of positive success probability. These are edge-disjoint tests, the stopping index has a geometric tail, and the successful path costs at most $2 t_0(j+1)^\alpha$. Concatenate and use Minkowski for the stated bound.

For a task with endpoints $a,b$ at sup distance $m$ choose $r=\lfloor\theta m\rfloor$, where $0<\theta<1/10$ and $2\theta^\delta<1$. Use the second layer directly for $m<2/\theta$. Otherwise inspect the first-layer noises on all edges from $Q_r(a)$ to $Q_r(b)$. Their number $k\ge c_\theta m^{2d}$. If the minimum $W$ exceeds $t_0$ (taken in the near-zero range), use the repair layer directly. Otherwise use a minimizing edge, with fixed tie rule, and repeat on the two gaps, each of length at most $r$. Gaps of length zero cost nothing.

All inspected first-layer edges of this task have length at least $m-2r$ in sup norm. Descendant inspections have length at most $(1+2\theta)r<m-2r$. Thus conditional on this inspection each child has the ordinary marginal law for a fresh task at its endpoints. Even if two subtrees used some same randomness their contributions can be bounded by Minkowski. Repair paths are never used to select first-layer edges.

For $0<t\le t_0$, $P(W>t)\le e^{-c k t^s}$. Integrating this bound gives $\|W\mathbf1_{\{W\le t_0\}}\|_p\le C_p k^{-1/s}$. The successful bridge contribution has norm at most $C_{p,\theta}m^\delta$, since its $\ell^1$ length is at most $d(m+2r)$. The failed-bridge contribution is at most $C_p m e^{-c k/p}$ by independence. For the total constructed cost, assuming inductively norm at most $A j^\delta$ for smaller distances $j$, conditioning on the parent inspection gives an unconditional bound
$$
 C_{p,\theta}m^\delta+2A(\theta m)^\delta.
$$
Choosing $A$ large closes the induction, including the bounded starting range. Original passage times can only be smaller. Jensen covers $0<p<1$.

## 3. Continuum subsequences

Write $D_n$ for multilinear interpolation on the product grid. The triangle inequality at grid points and the upper bound imply
$$
 \|D_n(z)-D_n(z')\|_p\le C_p |z-z'|^\delta,\qquad z,z'\in\mathbb R^{2d},\ p\ge1.
$$
Indeed for distances at least the mesh average over the interpolation vertices. For smaller distances the coordinate slopes on each crossed cell have norm at most $C_p n^{1-\delta}$, by the same estimate on neighboring grid points. Kolmogorov tightness on compact cubes with arbitrarily large $p$ gives the asserted local regularity in every limit. On locally uniformly convergent realizations of a subsequence one can approximate any three points by grid points and pass the metric axioms except separation to the limit.

For separation and the inverse topology, fix a rational center $a$ and rational radius $r>0$. Take the infimum of $D_n(x,y)$ over $x\in Q_r(a)$ and $y$ outside the **open** cube of radius $4r$ about $a$, restricting both points to a fixed compact cube (here boxes in continuum coordinates). If it is $<\varepsilon r^\delta$, then by convex interpolation one grid pair has this property. For large $n$ the grid pair crosses a discrete annulus of radius $3nr/2$ about the rounded center. Equation (1) bounds the probability by $C\varepsilon^s$ uniformly in the compact cutoff. This strict infimum event is open for uniform convergence there, so the bound passes to each limit. Increasing the compact cutoff through integers and then taking $\varepsilon\downarrow0$ gives almost sure strictly positive separation for each such annulus, including unbounded exterior. Countably many rational annuli separate any point from the complement of each of its Euclidean neighborhoods. Together with continuity this gives a true metric with the stated topology.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
