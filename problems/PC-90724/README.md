# Free-volume pressure and longer transverse coherence for aligned hard cylinders

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [Physics Commons PC-90724](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90724).

For the unit cylinders of [#5721](https://github.com/OpenRSI-Foundation/physics-commons/issues/5721) put $d=2/\sqrt3$, $K=4\pi/\sqrt3$ and $t=\log z$. I get the following as $t\to\infty$, with absolute constants throughout.

* The log partition function per unit volume is $d(t-3\log t)+O(1)$ in large cubes with arbitrary admissible boundary conditions. Every translation-invariant DLR state has $c/t\le\delta=d-\rho_1\le C/t$.
* Every such state carries centered spectral mass at least $c>0$ in $||q_\perp|-K|\le C/\sqrt t$, $|q_3|\le H$. On this set $\sup_q\limsup_{L\to\infty} S_{\mu,L}(q)\ge c\sqrt t$.
* For a local sixfold bond variable in a horizontal unit slab, its uncentered real correlation at horizontal distance $r$ is at least $1-C(1+r)/t$.

[#12854](https://github.com/OpenRSI-Foundation/physics-commons/issues/12854) proves a shell bound with scale $(t/\log t)^{1/3}$ in place of $\sqrt t$. The two improvements here are an upper bound on positional volume, including the vertical coordinates, and averaging distortion along segments. Neither the shell nor the bond estimate asserts infinite-range order at any fixed activity. The requested smectic interval remains open.

## Packing input

I use the [planar calculation and spectral transfer in #12854](https://github.com/yuema137/physics-commons-tasks/blob/1a198e465ad51e43d740e2fec30fdcd0a27a70a0/results/pc-090724-diffraction-shell/PC-90724-r1-v1.md). Here is the precise geometric input. Complete any finite unit-separated set on a large square flat torus of area $A$ by insertions until its covering radius is at most 1. Voronoi cells have bounded degree and diameter. For a cell $P$ of degree $m$, assign

$$
 e_P=|P|-h(6)-h'(6)(m-6),\qquad h(m)=m\tan(\pi/m)/4.
$$

Then $e_P\ge0$ and the sum plus the number of insertions is at most $C(dA-n)$, where $n$ counts original sites. Indeed the tangent polygon at inradius $1/2$ gives the Jensen bound $|P|\ge h(m)$, and the degree sum is at most six times the completed count by torus Euler counting. If $e_P$ is sufficiently small, the cell has six neighbors at distances $1+O(e_P)$, consecutive normal gaps $\pi/3+O(e_P)$ and circumradius below $0.7$ about its site. For the linear estimate, strict convexity first forces six sides with angles close to regular. Each tangent side has a central segment of uniformly positive length away from the other constraints, so increased offset costs at least a constant times the increase locally. Adjacent neighbors are unit-separated, bounding each angular gap below by $\pi/3-O(e_P)$, hence also above. These are the local estimates of #12854. For a stationary planar process, its stationary completion has expected error sum and insertion count per area at most $C\delta$ by the same argument with vanishing boundary-to-area ratio.

## Horizontal volume by encoding a spanning tree

Consider the original points in one slab of height one. For $0<b<1/10$, their unordered planar configuration volume on the torus is bounded above by

$$
 C^{A}\,(C\sqrt A/b)^3\, b^{2n}\exp[C(dA-n)/b]. \tag{1}
$$

Here and below constants may increase. Complete the set and use any rooted ordered spanning tree in the connected Voronoi adjacency graph. There are at most $\exp(CA)$ choices of abstract tree, size and original-site marks, by a traversal word and one bit per vertex. Round every lifted center to mesh $b$ in each coordinate, lifting along the tree and starting in a fundamental square. At each vertex record also one normal angle modulo $\pi/3$ to precision $b$ (use a cyclic grid of comparable step). The root data cost at most $(C\sqrt A/b)^3$ possibilities.

For the edge from $i$ to $j$ record one of six directions at the rounded parent angle. The vector to the child is within $C(b+e_i)$ of this unit direction by the local estimate, or trivially by bounded length when $e_i$ is large. Rounded angles of parent and child differ modulo $\pi/3$ by at most $C(b+e_i+e_j)$ since their common side gives opposite normals. Thus, after the direction choice, rounded child position and angle can be specified by three signed integer corrections of total absolute size at most $C(1+(e_i+e_j)/b)$, measured from the predicted grid values. The sum over edges is at most $C(A+(dA-n)/b)$ by bounded degree. Signed unary encoding gives at most the exponential of a constant times that total budget in possibilities. Each marked vertex now costs at most $Cb^2$ in residual volume. For labeled configurations one could assign labels to marks in $n!$ ways, canceled by the factorial. This proves (1) without integrating any artificial inserted point.

## A vertical constraint from sliding the slab

Take a cube of integer side $M$, embed its horizontal square in a torus of side $M+4$, and ignore the exterior. Let $V=M^3$, $A=(M+4)^2$, $N$ the total number and $D=dAM-N\ge0$. Split into integer height slabs. Fix all planar positions and slab memberships. I claim the allowed vertical volume is at most

$$
 C^N b^N\exp[C(D+A)/b]. \tag{2}
$$

For a point $i$ of height $s_i$ define $g_i$ as the lesser of 1 and the excess over 1 of the smallest upward height difference to a center within horizontal distance $0.9$, taking 1 if there is none. Admissibility makes this nonnegative. For $s_i<u<s_i+g_i$ the horizontal projection of the moving slab $[u,u+1)$ has no point within $0.9$ of $i$. For fixed $u$ these witnesses $i$ have heights in $(u-1,u)$, hence are horizontally unit-separated. Each witness falls in a completed cell of an inserted site or a cell with error above a fixed constant. Each such cell contains only boundedly many witnesses. Thus their count is at most $C(dA-n(u))$, where $n(u)$ is the slab count. Integration for $0\le u\le M+1$ gives

$$
 \sum_i g_i\le C(D+A),
$$

since $\int n(u)\,du$ loses only the first unit layer, of size at most $dA$.

For every $g_i<1$ choose its upward neighbor attaining the minimum. Memberships give only a bounded number of choices by planar separation in the next two slabs, including the option of no link for $g_i=1$. The links go strictly upward in slab index. For a fixed choice, majorize the allowed-volume indicator by $\exp[C(D+A)/b]\prod_i e^{-g_i/b}$, retaining nonnegative linked gaps and using 1 for each unlinked gap. Integrate from the lowest slab upward. Each linked coordinate costs at most $b$ by the exponential integral, each unlinked one at most $e^{-1/b}\le b$. This proves (2). Ties and slab endpoints are immaterial to the integral.

## Pressure and density

The global factorial becomes the individual slab factorials on specifying slab counts. Multiply (1) over slabs and apply (2). The sum over count vectors and the root factors cost $\exp(o(V))$ at fixed $b$ as $M\to\infty$. Including activity, the log weight at each count vector is at most

$$
 N(t+3\log b)+C V+C(D+A)/b+o(V).
$$

Take $b=B/t$ with fixed $B$ sufficiently large. The coefficient of $D$ after substituting $N=dAM-D$ is negative for large $t$. This gives the asserted upper bound. The matching lower bound follows from the diluted triangular lattice times the integers, spacing $1+4/t$ and independent balls of radius $1/t$ after trimming the exterior strip, as in #12854. Convexity between $t/2$ and $t$ now bounds the conditional mean density below by $d-O(1/t)$ after the volume limit. For the other direction let $C_1$ bound the absolute limiting pressure error in each fixed-$t$ estimate uniformly at high activity (upper and lower volume limits suffice). The forward secant from $t$ to $\lambda t$ bounds the limiting conditional density above by
$$
 d-\frac{3d\log\lambda-2C_1}{(\lambda-1)t}.
$$
Choose a fixed $\lambda>1$ making the numerator positive. Both secant bounds are uniform in boundary data, so averaging by DLR gives the claimed two-sided order for $\delta$. No differentiability of pressure is needed.

## Following segments instead of controlling a whole disk

In the stationary unit slab use the stationary completion. At planar location $x$ take the nearest original site, if within 1, then its nearest other original site if within 1.2 of the first. Let $H(x)$ be the sixth power of that bond's unit complex direction, or zero on failure. Any measurable tie choice works. Near a good cell with no insertion nearby the chosen bond is a Voronoi neighbor. Indeed every closest pair from a given site shares a side by the empty diameter disk. The local error controls the angle modulo $\pi/3$.

For the segment from 0 to $x$ let $E_x$ sum cell errors and insertion indicators over centers in its radius-five tube. Stationarity gives $\mathbb E E_x\le C\delta(1+|x|)$. If $E_x$ is below a small constant, a simple chain of adjacent cells along the segment, perturbed around vertices, joins the endpoint cells. It has length $O(1+|x|)$ by packing. The successive angle errors sum to $O(E_x)$ by the common normals. Thus $1-\operatorname{Re}(H(x)\overline{H(0)})\le C E_x$ also in the bad case by boundedness, proving the bond claim.

Choose the triangular lattice oriented by a normal of the initial completed cell, and a shortest reciprocal vector $p$ of this lattice. For an original site $y$ within radius $R$ of 0, use the segment to $y$ in the preceding argument. The phase error satisfies

$$
 |e^{-ip\cdot(y-y_0)}-1|\le C(1+R) E_y
$$

with $y_0$ the initial center. Each step differs from a unit lattice direction by $O(E_y)$ when the tube is good, and otherwise the bound is trivial. To average over random endpoints, partition the disk into unit squares. Each contains boundedly many sites. Replace the tube by the radius-eight tube to each deterministic square center. The expected sum of phase errors is therefore $O(\delta R^4)$.

With probability bounded below, at least $cR^2$ original sites are in the half disk by the mean count and deterministic packing. For $R=c_*\sqrt t$ with sufficiently small fixed $c_*$, Markov's inequality ensures that simultaneously the summed phase error is less than $cR^2/4$ with probability bounded below. With a smooth cutoff between zero and one equal to one on the half disk and supported on the disk (radii scaled by $R$), the Fourier sum thus has magnitude at least $c'R^2$ throughout a radius-$b_0/R$ disk about $p$ for small fixed $b_0$. Centering changes it by $o(1)$ by rapid decay. Integrating its expected squared magnitude over the deterministic annulus of that width gives at least $c'' R^2$.

This is exactly the input (2) of #12854 at the improved scale. Its spectral transfer applies unchanged. The slab spectrum weights the three-dimensional centered measure by $\mathrm{sinc}^2(q_3/2)$ and projects. The scaled cutoff convolution localizes a positive mass to the annulus enlarged by a constant factor, using uniform unit-cube spectral bounds from packing. Those bounds and the squared sinc tail remove $|q_3|>H$ with $O(1/H)$ loss. Gaussian differentiation gives infinite limsup on singular mass almost everywhere for that mass, or a density at least of order $R$ somewhere by the shell volume bound. This proves the claimed order of limits.

For physical context see the [density functional study by Capitán, Martínez-Ratón and Cuesta](https://arxiv.org/abs/0804.0189). The argument here uses the DLR ensemble directly. The bond bound is uncentered and cannot distinguish a nonzero mean from slow decay on the stated scale.

## Reproduction

Run `python -B -X utf8 check.py` with the Python standard library. See [recorded output](check_output.txt) and the [research summary](log.md). The script checks finite calculations. The analytic argument requires expert review.
