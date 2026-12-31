# From a finite minority connection to a norm

Use the [main note](README.md) conventions. All constants may depend on fixed $\beta\ge6$. We give details to separate the effect of a long minority connection from the cost of moving an entire phase.

## 1. Peierls bound

A finite connected set $S$ with connected complement, $b$ outgoing edges and a prescribed site in $S$ has at most $b\,144^b$ choices. Indeed the dual edge-cut plaquettes are connected by shared edges. Each component separately has even crossing parity around every elementary square since all the corresponding duals share an edge. Squares generate finite lattice cycles by commuting steps and cancelling backtracks, so parity integrated along paths defines a cut for each component. Minimality of a cut with both sides connected implies a single component. An exit along a positive coordinate ray gives at most $b$ starting faces since every occupied layer contributes at least four transverse exits. A doubled spanning tree of the faces takes at most $2(b-1)$ steps, with at most 12 neighbors per step. The finite side is recovered. Also
$$
 b\ge 6|S|^{2/3}
$$
by counting two ends per line and using the product bound on the three projection sizes. These are the estimates in [Yu, §2](https://github.com/hmyuuu/OP/blob/c85cde30e20de1fe00e65ca4f0872fc3e50f0b87/problems/PC-13165/proof.md).

In finite all-minus boxes take the plus component of 0, empty if 0 is minus, and fill its bounded complementary components in $\mathbb Z^3$. Its hull is free of pins and every outgoing edge disagrees. For a specified hull flip its spins, at cost in probability $\le e^{-2\beta b}$. Thus the boundary size has tail $\le\sum_{j\ge b} j(144e^{-2\beta})^j$. A connection out to sup distance $n$ requires at least $4(n+1)$ edges. In $\pi^-$ the radius tail follows by weak limits of finite events, so there is no infinite plus component. The same hull tail follows by taking limits first for bounded clusters, then removing the bound.

By FKG and translation invariance $q(y+z)\le q(y)+q(z)$. For $z\ne0$, $c\|z\|_\infty\le q(z)\le C\|z\|_\infty$ by the tail bound and the single-site lower probability $(1+e^{12\beta})^{-1}$ along one coordinate path. Increase or decrease constants for bounded nonzero $z$. Hence Fekete's lemma, symmetry and continuous extension from rational vectors give the claimed norm $\xi\le q$. We use $q(0)=-\log\pi^-(\sigma_0=+)$, whereas $\xi(0)=0$.

## 2. Cutting one long connection

For every large $n=\|z\|_\infty$ we claim some lattice $y$ satisfies, with fixed $\delta>0$,
$$
 q(y)+q(z-y)\le q(z)+C\log(2+n),\qquad
 \max\{q(y),q(z-y)\}\le(1-\delta)q(z).                   \tag{3}
$$

Except on an event of probability $\le e^{-q(z)}/2$, the hull has $b\le K n$ by a fixed choice of $K$. On a connection with this bound, look at integer cube shells of radii $n/4\le t\le n/3$. For all but $O(\sqrt n)$ shells the hull occupies less than half of each of the six square faces, since its total volume is $O(n^{3/2})$. The sum over all shells and faces of their within-face edge boundaries of the hull is $\le 2Kn$, as each edge appears at just one radius and at most twice. Some qualifying shell therefore has bounded total within-face perimeter.

On a square of side $m$ sites a subset of size $v\le m^2/2$ has relative edge boundary at least $(1-1/\sqrt2)\sqrt v$. There are at least $\sqrt v$ occupied rows or columns, of which at most $v/m$ are full. Thus the chosen shell has at most a fixed $K'$ cluster sites.

For each deterministic $t$ explore the plus component of 0 inside the radius-$t$ cube. Start at 0, testing all neighbors in the cube of reached plus spins. Stop expansion across the shell. Exposed plus sites all connect to 0, and the only exposed plus sites with unexposed neighbors are on the shell. Work first in a larger finite all-minus box. Given a history with at most $K'$ exposed shell plus sites, the remaining Gibbs law is bounded on increasing events by $e^{24\beta K'}$ times $\pi^-$ on the unexposed region, by changing exposed plus to minus and then using monotonicity. If $z$ connects to 0, the last exposed point along a simple plus path is one such $y$, followed by an unexposed neighbor $u$ connected to $z$ in the remainder. By subadditivity $q(z-u)\ge q(z-y)-O(1)$. The probability that $y$ was exposed plus is at most $e^{-q(y)}$, by domination by $\pi^-$. No restriction on the *whole* hull is included in the conditioning. Summing over $t,y,u$ and passing to the infinite box gives
$$
 \tfrac12 e^{-q(z)}
 \le C(1+n)^3\max_{n/4\le\|y\|_\infty\le n/3}
                        e^{-q(y)-q(z-y)} .
$$
Finite-box connectivity converges by the uniform radius tail. Both summands in the minimizing cost are at least $cn/4$. This proves (3).

## 3. Splitting the fractional pieces

Start with the single vector $2z$ of coefficient $1/2$, total displacement $z$ and cost $q(2z)/2$. At each step freeze coefficients 1 and discard zeros. For each fractional vector above a fixed large $q$-threshold replace it by the two children of (3), each inheriting its coefficient. This preserves displacement and adds at most $C\log(2+q(2z))$ per split. Keep smaller fractional vectors intact. Minimize the weighted cost over the unfrozen coefficients in $[0,1]$ preserving their total vector. A minimizing extreme point exists by compactness and has at most three fractional entries, since otherwise their columns admit a nonzero linear dependence permitting perturbations of both signs.

Each round splits at most three pieces. Along an unfrozen lineage still above threshold, cost **per vector** contracts by a fixed factor. Thus after $O(\log(2+\|z\|_\infty))$ rounds all remaining fractional pieces have bounded size. Their combined displacement is integer by subtraction of frozen vectors, and costs $O(1)$ to connect. Subadditivity gives
$$
 q(z)\le\tfrac12 q(2z)+C\log^2(2+\|z\|_\infty).
$$
Iterating at $2^j z$ and summing the errors with weights $2^{-j}$ proves (2) of the main note. No strict convexity or preferred direction has been assumed.

## 4. Finite boxes

Let $D$ be a sup-norm cube with all-minus pins, with 0 and $z$ at least $m$ from its boundary, and let $\tau_D$ be the plus connection probability inside it. Then
$$
 0\le e^{-q(z)}-\tau_D\le C(1+|D|)e^{-cm}.                      \tag{4}
$$
For instance couple the restriction of $\pi^-$ to $D$ with the pinned law. First sample the upper boundary spins with their law under $\pi^-$ and take lower boundary spins all minus. By the spatial Markov property the given boundary determines each interior kernel. Starting from the boundary, explore all upper plus clusters touching it, revealing neighboring spins until surrounded by upper minuses. At each step use monotone single-site coupling conditional on the revealed pairs, choosing the next site by past upper spins only. Both conditional kernels on the remaining domain are ordered by their boundary data. This sequential construction has the specified marginals by recursive coupling of the residual kernels. On termination all revealed sites neighboring unexamined ones have both spins minus, so use the identical remaining kernel. A discrepancy inside distance $m/2$ of the origin requires an upper plus connection from a boundary site to distance at least $m/2$. If the upper component of 0 stays within this inner cube and no such discrepancy occurs, its connection is preserved. The radius tail proves (4), including the possibility of a path leaving $D$.

In particular take $m=\lceil C_1(1+\|z\|_\infty)\rceil$ with sufficiently large $C_1$ and $D$ of side $O(m)$, for example radius $2m$ centered at 0. The additive error is at most $e^{-q(z)}/2$. The resulting finite-volume cost exceeds $\xi(z)$ by at most $C\log^2(2+\|z\|_\infty)$. This is an order estimate with model-dependent constants. It supplies no numerical value of $\xi$.
