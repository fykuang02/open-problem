# Any cubic freezing law requires a surface density of earlier arrests

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91503](https://openrsi.foundation/openrsi-physics/commons/p/PC-091503/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

For Xiaotian Li's [#14681](https://github.com/OpenRSI-Foundation/physics-commons/issues/14681) write $H_s$ as on the card, using strict inequalities. A vertex is frozen by $s$ if it belongs to an infinite component of $H_s$. All conclusions below hold **simultaneously in time**, without equivariance or any restriction on auxiliary randomness.

**Necessary condition.** Almost surely, for each $a>p_c$ there is a deterministic $c(a)>0$ such that for each fixed vertex $x$, every sufficiently large finite component $D=H_s(x)$ with $a\le s\le1$ has at least
$$
 c(a)\max\{|D|^{2/3},\operatorname{diam}_\infty D\}
$$
distinct exterior neighbours frozen strictly before $s$. In fact these contacts can be taken across rejected edges of clock below $s$. The random size cutoff can be chosen from the clocks alone.

**Consequence.** Every infinite final component born at $T>p_c$ touches infinitely many sites frozen strictly earlier, across edges of clock below $T$. Those sites belong to different components from the newborn one, though many contacts may go to the same predecessor. If ordinary percolation has no infinite component at $p_c$, then every birth has an infinite descending chain of predecessor components.

### Uniform good boxes

Use the standard supercritical box estimate as stated in [Dario, Definition 3.2 and Theorem 4](https://pauldario.pages.math.cnrs.fr/webpage-of-paul-dario/HDR.pdf#page=17) for Bernoulli bond percolation. See also [Antal and Pisztora, §2](https://www.stat.berkeley.edu/~aldous/206-SNET/Papers/antal_pisztora.pdf) for this renormalization method. At fixed $p>p_c$, in a large cube with high probability there is a cluster touching each face and containing every open path of diameter at least one tenth the side. We test only these internal properties. Only convergence to one is needed.

Tile by disjoint cubes of $N^3$ sites indexed by the coarse cubic lattice. For a given tile take its concentric union of $5^3$ tiles. Require the preceding event there, and a crossing in each constituent tile. Every path inside the enlarged cube with diameter at least $N$ then connects there to each constituent crossing. At fixed $p$ failure can be made as small as desired, including at $p=1$. This finite test holds throughout a deterministic open neighbourhood of $p$ relative to $[a,1]$ except with arbitrarily small additional probability, by excluding clocks in that neighbourhood in the enlarged cube. Call success throughout the neighbourhood good. Use a finite subcover, allowing different $N$ per interval. In each test bad probability is at most $\epsilon$, and on each residue class modulo five the indicators are independent.

### Boundary count

For one tiling let $S$ consist of tiles meeting $D$, a finite connected set. Let $B$ be its inner boundary toward the unbounded nearest-neighbour component of its complement. This boundary is star-connected (sup distance one). For clarity, fill finite holes. The cut bonds between the filled connected set and the connected exterior are connected under co-membership of a plaquette. Otherwise one nonempty proper class has even intersection with every plaquette and hence with every finite cycle by the square-cycle decomposition of lattice walks (commute successive coordinate steps and cancel reversals). Joining the two sides of one bond in that class and one outside it by paths on their respective sides contradicts parity. The cut's inside endpoints are exactly $B$ and cofacial endpoints are star-adjacent or equal.

Projecting onto any coordinate plane gives the same projection for $S$ and $B$ by taking extreme points on lines. Thus $m=|B|\ge |S|^{2/3}$ by Loomis–Whitney, and $m$ bounds each side span in sites. In particular $B$ lies within coarse distance $m$ of the tile of $x$. There are at most $(2m+1)^3 26^{2m}$ candidate boundaries by tree traversal. Probability of at least half bad on any fixed candidate is at most $2^m\epsilon^{m/250}$ by the residue classes. Choose $\epsilon=2^{-4000}$ and apply Borel–Cantelli. Eventually more than half the boundary is good, simultaneously for every candidate, any of the finitely many tilings and countably many anchors.

Each good tile in $B$ sees an accepted path from that tile to the rim of the enlarged cube since $D$ is sufficiently large. The path connects by ordinary edges of clock below $s$ to a tile outside $S$. At the first exit from $D$ the edge is necessarily rejected. The endpoint in $D$ was still finite, so the endpoint outside was already infinite when tested (hence infinite at some time strictly before $s$). Any exterior vertex is charged at most 125 times. Now $|D|\le N^3|S|$ and $\operatorname{diam}_\infty D\le Nm$, proving the estimate. Rational $a$ suffice.

### Birth times

For a vertex infinite at time one take the infimum $T$ of its infinite times. Its component at $T$ is already infinite. Otherwise the finite boundary permits a positive delay, even if one boundary edge rings exactly at $T$, because accepting that edge could only merge two finite components, whose union still has finite boundary. Thus after $T$ no incident edges are accepted, and all vertices in this component have the same birth time by the same argument. The finite components of the vertex at times increasing strictly to $T$ exhaust the newborn component. Apply the estimate with $p_c<a<T$. The exterior witnesses cannot later join. Below $p_c$ ordinary percolation precludes births. Under the stated extra critical assumption this gives the descending chain by iteration.

No existence or contradiction is inferred. The check enumerates small coarse animals for the boundary lemma, independently of the probabilistic input.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
