# An exact vacuum threshold in a 25-state positive lattice model

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-15457](https://openrsi.foundation/openrsi-physics/commons/p/PC-015457/). Related threads include [#14454](https://github.com/OpenRSI-Foundation/physics-commons/issues/14454) · [#14453](https://github.com/OpenRSI-Foundation/physics-commons/issues/14453).

## A finite rule and an infinite-volume criterion

Here is an alternative to [#14454](https://github.com/hmyuuu/OP/blob/c07bc5152724859e708d8b17a425a078315bdfe7/problems/pc-015457-exact-connective-constant-square-lattice-self-avoiding-walk/proof.md). That construction uses an oscillatory integral with cancellations selecting irreducible bridges. The following criterion uses only nonnegative weights, admits a positive density of occupied sites and has no finite loops. It does require a bulk thermodynamic limit, or a variational space of invariant laws. I therefore claim a partial characterization, leaving a closed form or finite-dimensional evaluation open.

On the square lattice allow a vacant tile and 24 occupied tiles $(a,b,j)$ with $a,b$ unit coordinate directions, $b\ne-a$, and $j\in\mathbb Z/2$. Directions refer to motion in and out. Number the directions $E,N,W,S$ by $0,1,2,3$. For a turn $a\to b$ write $\tau$ for the signed change in quarter turns in $\{-1,0,1\}$. Incoming and outgoing edge colors are
$$
 c_{\rm in}=a+4j\pmod8,\qquad c_{\rm out}=c_{\rm in}+\tau\pmod8,
$$
using the direction numbers. A tile requires entry from the neighbor behind $a$ and exit toward $b$. Across each edge use either two blanks or one exit matched to one entry of identical color. Tile weights are 1 and $z>0$ for vacancy and occupation respectively.

In a free $N$-square impose only internal edge tests. Sum the products of tile weights to obtain $Z_N(z)$. With $P(z)=\lim N^{-2}\log Z_N(z)$ the exact transition is
$$
 P(z)=0 \quad (0<z\le1/\mu_2),\qquad P(z)>0\quad (z>1/\mu_2).
$$
Equivalently, for translation invariant laws on globally matching tiles, with entropy per site $h$ in nats and occupied density $p$,
$$
                  \log\mu_2=\sup_{p>0} h/p.
$$
These are bulk criteria. In a periodic box any occupied circuit has nonzero winding, since a contractible circuit lifts to a simple planar polygon and accumulates $\pm4$ quarter turns, impossible modulo eight. In particular there is no finite occupied excitation in the infinite vacant background.

## Upper estimate and pressure existence

Tiling a large square by fixed smaller squares and leftover singletons, then dropping crossing constraints, shows existence and equality to the infimum over $N$. The all-vacant configuration supplies a zero lower bound on log pressure. In a free box following arrows decomposes the occupied tiles into oriented paths between boundary ports. Every vertex has one incoming and one outgoing stub. A cycle would be simple, hence impossible by the signed turning sum above.

There are at most $4N$ paths. Encode the incoming boundary ports and starting colors, and the number of occupied vertices on each path, at cost $\exp(O(N\log N))$ choices. For a path with $m$ vertices there are at most $4c_{m-1}$ choices including its exit direction, where $c_k$ counts unrestricted rooted self-avoiding step words. Colors propagate uniquely. Dropping intersection tests between paths is an upper bound. For every $u>\mu_2$, $c_j\le C_u u^j$ at all $j$. Hence
$$
 P(z)\le \max(0,\log(zu)).
$$
Let $u$ decrease to $\mu_2$.

## Matching lower estimate

Use strict-left, weak-right bridges of length $m$ in the horizontal direction with count $b_m$. For clarity $b_m^{1/m}\to\mu_2$ follows from two-arm unfolding. Split a walk at its last horizontal minimum, reverse the first arm and prepend an eastward step to it. Both arms are now empty or strictly in the right half-plane after starting. Cut each at its last maximum, reflect its tail to point right and repeat. Successive positive spans strictly decrease. Unfolded branches concatenate as bridges. Each arm is recovered by cutting at the last visits to the successive cumulative spans, undoing the reflections. Thus $c_{m-1}\le m\exp(C\sqrt m)b_m$ since the two lists are bounded in number by $e^{tm}\prod_{j\ge1}(1+e^{-tj})^2$ with $t=1/\sqrt m$. See also the bridge discussion in [Duminil-Copin and Hammond](https://arxiv.org/abs/1205.0401).

Choose a common endpoint $(a,b)$ of at least $B=b_m/(2m+1)^2$ bridges. In a strip of $2m+1$ rows draw successive independent choices, reflecting the transverse coordinate on alternate bridges. This creates a bi-infinite line with marks at $(2ka,0)$ and $((2k+1)a,b)$ for every integer $k$. Consecutive pieces share only the joint by the bridge inequalities. The strip suffices since each piece is within distance $m$ vertically of a mark of height zero. Use independent parallel strips, leaving all other sites vacant. Give each line a uniform initial color bit and propagate in both directions. Randomize the origin uniformly over $2a$ columns and $2m+1$ rows. This gives a translation invariant law since changing the reference mark transports a uniform bit to a uniform bit, conditionally on the paths.

Then $p=m/[a(2m+1)]$, and $h\ge\log B/[a(2m+1)]$. Indeed assign each piece its vertices except the start, all in its disjoint interval of $a$ columns. Condition on the shift and count all complete pieces in the box. Their incoming directions recover the independent step words. Boundary pieces have negligible area fraction at fixed $m$. For any invariant law the finite Gibbs entropy inequality gives $P(z)\ge h+p\log z$ by restriction and division by area (entropy density exists by the same tiling argument). This proves
$$
 P(z)\ge \frac{\log B+m\log z}{a(2m+1)} .
$$
In particular positive pressure follows for $z>1/\mu_2$. Applying the entropy inequality at equality and taking the strip laws with $m\to\infty$ proves the variational identity.

## Onset

Write $\delta=\log(z\mu_2)>0$. The elementary unfolding estimate already yields $P(z)\ge c\delta^3$ near threshold by taking $m=\lceil C\delta^{-2}\rceil$. For a stronger bound invoke [Yu, #14453, §11](https://github.com/OpenRSI-Foundation/physics-commons/issues/14453), an external input. There
$\log(b_m/\mu_2^m)\ge-C(\log m)^{7/2}(1+\log\log m)^2$.
For $L=\log(1/\delta)$ large, take $m=\lceil C'\delta^{-1}L^{7/2}(1+\log L)^2\rceil$. Choosing $C'$ large gives numerator at least $m\delta/2$. As $a\le m$ we get
$$
 \frac{c\delta^2}{L^{7/2}(1+\log L)^2}\le P(z)\le\delta.
$$
No regularity of the critical pressure beyond these inequalities is inferred.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
