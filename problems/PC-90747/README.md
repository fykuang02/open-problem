# PC-90747 · A quantitative deficit from complete pairing at the cubic bridge transition

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090747/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5779)

**Partial result.** For the mutually avoiding homologous-contact cubic bridge model in the problem, write $\mu=\mu_3$. I obtain
$$
 \beta_c\le\log\mu-\Delta,\qquad
 \Delta=\frac{1.9}{330}\log(1+330/520)>0.00282,\qquad
 f'_+(\beta_c)\le0.9997 .
$$
The last estimate excludes a jump to complete pairing. It supplies no positive lower bound on the jump or on $\beta_c$. The proposal already proves strict inequality for $\beta_c$ by inserting a fixed three-step bubble. Strictness alone also implies some unspecified slope deficit by the counting argument at the end. Here the improvement is quantitative and comes from a linear supply of local choices along typical single bridges.

I use the bridge growth theorem as in the proposal and the deliberately weakened rigorous bounds $4.57<\mu<4.76$ from [the survey on connective constants, Table 1](https://personal.math.ubc.ca/~slade/kahane.pdf#page=3). The derivation does not assume independent Poland–Scheraga loops or the network exponent estimates discussed in [Kafri, Mukamel and Peliti](https://arxiv.org/abs/cond-mat/0007141) and [Carlon, Orlandini and Stella](https://arxiv.org/abs/cond-mat/0108308).

## 1. Crowding versus available moves

For an $n$-step self-avoiding walk $v_0,\ldots,v_n$ let $C$ count unordered nearest-neighbor pairs of vertices not consecutive along it. These are single-walk adjacencies, distinct from the interstrand contacts $m$ of a double bridge.

Walks with $C\ge0.41n$ are exponentially negligible among single bridges. Indeed, grow a walk by uniform choice among unvisited neighbors until stuck or at length $n$. At each interior vertex with $c_i$ earlier neighbors other than its predecessor there are $5-c_i$ choices. Since at most five adjacencies can end at $v_n$, $\sum c_i\ge C-5$. Every such completed walk has probability at least
$$
 (6\cdot 5^{n-1})^{-1}(5/4)^{C-5}
$$
by $1-c/5\le(4/5)^c$. The exponential base for the exceptional count is at most $5(4/5)^{0.41}<4.57$. Thus the remaining bridges still have growth constant $\mu$.

A turn has two perpendicular steps. Let $T$ count turns and $F$ count turns whose alternative square corner is unoccupied. For each edge $e=(v_j,v_{j+1})$, let $b_e$ count the four perpendicular unit directions for which **both** shifted endpoints are unoccupied. Let $U$ count three-step U-turns (the first and last steps are opposite), so $U\le C$. I claim
$$
 \sum_e b_e(b_e-1)+4F\ \ge\ 6n-10C . \tag{1}
$$

Count occupied shifted endpoints over edges and transverse directions with multiplicity. An adjacent vertex reached by a walk step contributes $2T$ in total, once on each side of a turn. Every other occupied endpoint uses a nonconsecutive adjacency, counted at most four times since either end can be incident to at most two walk edges. Thus the tally is at most $2T+4C$.

For a lower bound count one for every blocked direction, giving $4n-\sum b_e$. Among these directions, $2T-U$ involve at least one vertex reached by a walk step. Indeed a direction is counted twice from the two ends exactly at a U-turn. Each of these directions contributes a second occupied endpoint unless the unused corner of the corresponding turn is empty. At most $2F$ directions fail this way. Comparing the two tallies gives $\sum(b_e-1)+2F\ge3n-4C-U$. Use $b(b-1)\ge2(b-1)$ for integers $0\le b\le4$ to obtain (1).

## 2. Decorations and an injective count

Use only the remaining single bridges and duplicate them. Add a common first step $+e_1$ before the bridge and a common last step $+e_1$ after it. Use the following moves on the original part.

* At a free turn keep strand one and reroute strand two through the empty corner. This gives one missing contact at unchanged length.
* At an edge with two different available directions choose an **ordered** pair of them. Each strand traverses its own shifted edge with one step out and one step back, replacing one step by three. This adds two steps per strand but leaves the number of contacts unchanged.

Make four formal copies of a corner choice, each with one quarter of its activity. Use a conflict graph on the resulting choices. Conflict means sharing a vertex of the original replacement segments (including endpoints), or using a common new vertex. Each corner segment has three old vertices and one new one, each detour has two old and four new ones.

Let an empty vertex have $d$ occupied nearest neighbors. It is used by at most $4d$ tagged switches. Both neighboring walk endpoints of such a switch are among these $d$, and each is an endpoint of at most two switches before tagging. For a detour, choose one of the $d$ neighboring walk vertices. At most $\min(2,6-d)$ incident edges there are possible since the next vertex along the shifted edge must be another empty neighbor of the given empty vertex. There are at most six ordered pairs containing the specified shift direction. Thus each new vertex costs at most $4d+6d\min(2,6-d)\le64$ candidates. Old segment overlaps cost at most $5\cdot4+4\cdot12=68$, by counting turn centers and edge starts that intersect a given segment. Hence the closed neighborhood has at most $4\cdot64+68\le330$ members.

Exclude moves involving the original first vertex. A new vertex is at most one coordinate unit outside the original interval in $x$ and at least zero in the original coordinates, since the involved old vertices have $x\ge1$. Discard choices hitting the added last vertex, at cost at most 64. The padding now guarantees both bridge inequalities. By (1) the graph still has $M\ge1.9n-O(1)$ vertices. Independent sets give admissible pairs since new vertices avoid all old and other new vertices.

Forgetting the formal tags, the pair determines the construction. In the contact record every maximal run of one missing contact is a switch and every run of two is an edge detour. Reconstruct from strand one by collapsing the latter segments to a step, and remove the padding. Ordered directions are read off the two strands. The tag weights sum exactly to the physical weight, even for several switches.

## 3. Entropy gain

For a graph of closed neighborhoods at most $D_0=330$ the independent-set partition polynomial $Z(t)$ satisfies
$$
 \log Z(t)\ge \frac{M}{D_0}\log(1+D_0 t).
$$
With common activity $t$ a vertex is occupied with probability $t/(1+t)$ times the probability that its neighbors are vacant. Sum the union-bound lower estimates for those vacancy probabilities. The expected size is at least $Mt/(1+D_0 t)$, so integrate $Z'/Z$ from zero.

Set $q=e^\beta$, $z=\mu^{-2}$ and give a pair of length $l$ weight $q^m z^l$. For $0\le\beta\le\log\mu$ each tagged switch has relative activity $1/(4q)$ and each detour has activity $z^2$. Both exceed $1/520$ by the quoted bounds. Each remaining single bridge therefore contributes at least
$$
 (qz)^{n+2}\exp\{n\Delta-O(1)\}.
$$
For $\beta>\log\mu-\Delta$ in this range, summing over these bridges grows exponentially in $n$. But if $f=2\log\mu$, supermultiplicativity gives $B_l(\beta) z^l\le1$ separately for every $l$. Our lengths lie between $n+2$ and $3n+2$, a contradiction. This proves the critical bound.

## 4. Consequence for the right slope

At $\beta_0=\log\mu-\Delta$, count pairs with at most $\eta l$ missing contacts, $\eta=0.0003$. The first strand has at most $\mu^l$ choices. For a fixed set of $j$ missing contacts the second strand is forced elsewhere and has at most five choices at each missing contact because the first step is shared and backtracking is forbidden. The total critical-fugacity weight is at most
$$
 e^{-l\Delta}\sum_{j\le \eta l}{l\choose j}(5 e^{-\beta_0})^j
 \le (l+1)\exp\{l[-\Delta+H(\eta)+\eta\log(5e^\Delta/4.57)]\},
$$
where $H$ is binary entropy in nats. The exponent in brackets is below $-0.00006$. At $\beta_c+t$ the same weight is at most this bound times $e^{lt}$, negligible for all sufficiently small fixed $t>0$. The complementary weight is at most $e^{lt(1-\eta)}B_l(\beta_c)z^l$. Taking logarithms and the thermodynamic limit gives the asserted right-slope bound.

[Check](check.py) · [Output](check_output.txt) · [Work record](log.md). The script checks (1), admissibility and decoding on small bridges, bounds the graph count, and checks the numerical margins by rational inequalities. These are checks of the proof, not numerical estimates of the critical point.
