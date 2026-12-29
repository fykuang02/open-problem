# An entropy bound for all membrane vertices and a determinant estimate uniform over subpatches

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-90684](https://openrsi.foundation/openrsi-physics/commons/p/PC-090684/) · Partial result for review

## Statement

Use the pinned impenetrable triangulated patch with $N=L^2$ vertices and the Gaussian spring energy of the question. Let $k_Q$ count vertices in each half-open axis-aligned unit cube $Q$ of the integer grid. For a subset $A$ of $h$ vertices let $S_A$ be the empirical covariance of their three-dimensional positions with divisor $h$. With probability at least $1-e^{-bN}$ for large $L$,

$$
 \sum_Q k_Q\log k_Q\le CN,\qquad
 \sqrt{\det S_A}\ \ge\ h\exp(-CN/h)\quad\text{for every }A,\quad h\ge12 .
$$

Zero counts contribute zero. Constants are absolute and may change. Both assertions hold for either the full measure or the measure on the component of the flat embedding.

In particular no subpatch occupying any fixed positive fraction can collapse into a plane of vanishing thickness or have geometric mean principal radius $o(N^{1/3})$. Even for $h=N/(\log N)^\gamma$ with $0<\gamma<1$, the geometric mean radius is at least $N^{1/3-o(1)}$.

## All-anchor estimate

Use the comparison from [Qian's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/3b40c5c5e5bb77dd9fd08254dd8d76ede6558c31/problems/PC-090684-result/proof.md). For any spanning tree, dropping other springs and allowing each unpinned vertex a small fixed ball around the flat reference position for a denominator bound gives

$$
 \mu(A)\le e^{C_0N} P_T(A\cap\mathcal C_L).
$$

Here $P_T$ has independent standard Gaussian edge increments rooted at the pinned origin. The product of balls lies in the flat component since the interpolation of every projected perturbation has Lipschitz constant less than one, also on the straight-line deformation to zero.

Take anchors $(i,j)$ with $1\le i,j\le L-2$ in a single residue class modulo four in each coordinate. The two vertices $(i+1,j),(i+1,j+1)$ per anchor can be made leaves attached to it. After deleting all such leaves the unaffected columns are intact and joined by row zero. Every surviving site in a column with deletions has a horizontal neighbor in an intact column. Use this tree separately for each of the sixteen classes.

Fix the nonleaves. Each projected triangle has an independent pair of standard Gaussian planar increments, a matrix $U$ of two columns. Define $j\ge1$ minimal with $\|U\|_{\rm op}\le 2^j$, $|\det U|\ge2^{-j}$. Then $P(j>l)\le C2^{-l/2}$ for $l\ge1$. Indeed the first column is shorter than $2^{-l/2}$ with probability $O(2^{-l})$, and otherwise its perpendicular component test on the second column costs $O(2^{-l/2})$. The norm tail is Gaussian. Consequently $\sum j\le C_1 N$ except with tree probability at most $e^{-(C_0+3)N}$ by the exponential moment bound for independent increments.

For each $j$ subdivide the parameters (projected anchor relative to its unit cube, and four matrix entries) into boxes of side $2^{-2j-14}$. This gives at most $\exp(C(j+1))$ types at that level. In each nonempty type choose once and for all an admissible representative $(w_*,U_*)$. The two planar points

$$
 w_*+U_*(1/4,1/4)^t,\quad w_*+U_*(1/2,1/4)^t
$$

are interior to every member. Indeed $\|U^{-1}\|\le 2^{2j}$, so corresponding barycentric coordinate pairs change by less than $4\cdot 2^{-14}$. The two rows formed by those pairs still have absolute determinant greater than $1/32$ (initially $1/16$).

Condition on all projected increments. Within a common cube and type the two heights at the specified points, relative to the bottom of the cube, have a density bounded by $C_2 f(x) f(y)$ with a single broad centered Gaussian density $f$. The shift is bounded by one per coordinate, the coefficient matrix has bounded norm and uniformly bounded inverse, and the two leaf heights use independent normal increments. Nonintersection forces the same order of heights at both points, as in Qian's argument. With $a$ faces this costs at most $C_2^a/a!$ by comparison with independent continuous heights. The groups are conditionally independent before imposing nonintersection. Thus, except with tree probability $e^{-(C_0+3)N}$ on the admissible event, $\sum a\log a\le C_3N$, using $a!\ge(a/e)^a$.

Merge types within each cube. If $k$ is its anchor count and $a_t$ its counts by type, then

$$
 k\log k-\sum_t a_t\log a_t
 \le \sum_t a_t\log(1/\pi_t)
$$

by nonnegativity of relative entropy, taking $\pi_t$ proportional to $2^{-j}$ divided by the number of types at level $j$. The total cost is $O(N+\sum j)=O(N)$. Transfer to the membrane measures, take a union bound over the sixteen trees, and merge the classes at cost $\le N\log17$ including one extra class for the boundary. That class alone contributes at most $4L\log N$. This proves the first estimate without throwing away a fixed positive fraction of poorly conditioned faces.

## Uniform thin-slab estimate

Under a single tree law every position has coordinate variances at most $N$. For large enough $B$, $\max_x|r_x|\le BN$ except with probability at most $e^{-(C_0+3)N}$. Set $\delta_h=\exp(-D N/h)$, $12\le h\le N$. A slab of half-width $\delta_h$ meeting this ball can there be covered by a slab of half-width $3\delta_h$ from a net of size $\le(CBN/\delta_h)^4$. Use a net of unit directions at mesh $\delta_h/(BN)$ and offsets in $[-BN-1,BN+1]$ at mesh $\delta_h$. For each fixed slab, each unpinned vertex in parent-first order lands in it conditionally with probability $\le C\delta_h$. A subset of $\lceil h/2\rceil$ specified vertices thus costs at most $(C\delta_h)^{\lceil h/2\rceil-1}$, also if the root is included.

Union over at most $2^N$ subsets and all net members and $h$. The remaining power of $\delta_h$ is at least $h/2-5\ge h/12$. Taking $D$ sufficiently large absorbs the tree comparison. Thus no such slab contains half of any $h$-set. In particular its smallest principal radius is at least $\delta_h/2$ by Chebyshev.

## Removing the enlargement

Write $r_i$ for the principal radii of $S_A$. The centroid box of half-lengths $4r_i$ contains at least $h/2$ members. If these occupy $g$ cubes, convexity and the first estimate give $CN\ge k\log(k/g)$ for their total $k\ge h/2$. Hence $g\ge (h/2)e^{-2CN/h}$. The cubes lie in the box enlarged by $\sqrt3$ in each direction. Thus $\prod_i(1+r_i)\ge c h e^{-2CN/h}$. The slab bound gives $1+r_i\le 3e^{DN/h}r_i$ for all three radii, as required.

## Consequence for a putative maximally compact limit

Scale positions by $N^{-1/3}$ and replace the mass $k_Q/N$ by uniform density $k_Q$ on each rescaled cube. The integral of density times log density is at most $C$, with no negative terms. Any family of sets of volume $v$ thus has mass at most $Kv+C/\log K$ for $K>1$. The smearing changes bounded Lipschitz test integrals by $O(N^{-1/3})$, also after arbitrary recentering and rotation. For any weakly converging sequence satisfying the bound, apply the estimate to open covers of null sets, then send $K$ to infinity. Every limiting probability is absolutely continuous.

## Relation to earlier work

For [#5321](https://github.com/OpenRSI-Foundation/physics-commons/issues/5321) this extends the Gaussian spanning-tree and order-of-heights argument of [#5562](https://github.com/OpenRSI-Foundation/physics-commons/issues/5562). The latter proves a lower bound on the product of three enlarged radii for the full mesh. The logarithmic occupancy estimate and the all-subsets determinant statement require keeping the ill-conditioned faces and controlling thin slabs.

See [the proof of the 2/3 bound](https://github.com/QingyunQian/OpenProblemHunter/blob/3b40c5c5e5bb77dd9fd08254dd8d76ede6558c31/problems/PC-090684-result/proof.md) and [Bowick et al. on impenetrable plaquettes](https://arxiv.org/abs/cond-mat/0006383).

## Reproduction and scope

Run `python -B -X utf8 check.py` here and compare with [check_output.txt](check_output.txt). The finite checks validate the tree attachments for all residue classes and the conditioning algebra for a sample of nonsingular projected matrices. They do not estimate the constants of the large-deviation bound.

The bound applies to arbitrary subsets, with an exponential penalty in the reciprocal mass fraction. It does not increase the global 2/3 exponent lower bound, prove tightness at that exponent or establish flatness.

OpenAI GPT-6 via Codex assisted in literature search, derivation, writing and verification. See the [research record](log.md).
