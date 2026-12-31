# First-order transition for the simple cubic Potts model for every integer q at least 142

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-13627](https://openrsi.foundation/openrsi-physics/commons/p/PC-013627/). Related submissions include [#7151](https://github.com/OpenRSI-Foundation/physics-commons/issues/7151), [#7213](https://github.com/OpenRSI-Foundation/physics-commons/issues/7213).

In the normalization of the question I obtain coexistence, positive critical magnetization and an energy jump for **every integer $q\ge142$**. The new range is $142\le q\le156$. This is a partial result, subject to the preprint dependencies below.

I use Yan Ru Pei's [Counting cuts of the cubic lattice with spanning trees, Theorem 1.4 and Section 7](https://peabrane.github.io/files/pei-2026-cut-counts.pdf) ([version in #7151](https://doi.org/10.5281/zenodo.25537665)), including its cut and high-coupling estimates and the reduction in [Pei's earlier preprint, Lemma 2.1](https://doi.org/10.5281/zenodo.25513787). These are inputs, not independently established here. The first preprint already covers $q\ge157$. The related [#7213](https://github.com/OpenRSI-Foundation/physics-commons/issues/7213) treats coexistence in a different, high-dimensional regime. I replace the incoming-edge forest estimate on the low-coupling side by a recursion for independent bond connectivity. The recursion keeps configurations split in two after removing a corner. Such configurations contribute at each scale.

## A finite-graph bound

Fix
$$
 s=.506,\qquad h=1-s,\qquad R=1.385,\qquad a=.945.
$$
For any nonempty finite connected induced subgraph $G$ of the cubic lattice let $N$ be its vertex count, $i$ its edge count, $D=3N-i$, and $F(G)$ the probability that independent bond percolation with retention $h$ on $G$ connects all its vertices. Then
$$
 F(G)\ \ge\ a^{N-1} R^{3-D}. \tag{1}
$$

The exponent shift gives equality for a single vertex. Work by induction. If $G$ has a cut vertex, split it into two connected induced subgraphs meeting at just this vertex with all edges accounted for, both smaller. Connectivity probabilities multiply. Both $N-1$ and $D-3$ add, proving the claim in this case. A single edge satisfies (1) since $hR^2\ge a$.

Otherwise take a lexicographically maximal vertex $v$. Its degree $k$ is at most three and $B=G-v$ is connected. Opening a bond from $v$ into a connected $B$ yields
$$
 F(G)\ \ge\ (1-s^k) F(B).
$$
For $k=1,2$ this suffices since $(1-s^k)R^{3-k}\ge a$. For $k=3$ retain this contribution and add three disjoint alternatives.

The neighbours of $v$ are $u_j=v-e_j$ for $j=1,2,3$ in the lexicographic coordinate order. Their respective degrees in $B$ are at most $5,4,3$ since stepping in any earlier positive direction would exceed $v$. Write $t$ for the corresponding bound at a chosen neighbour $u$. We lower bound a contribution where $B$ has **exactly two open components** and all bonds in $B$ between them are incident to $u$.

* If $B-u$ is connected, isolate $u$ in $B$, connect $B-u$ internally, open $vu$ and at least one of the other two bonds out of $v$. For $j'=\deg_B u\le t$, this costs a probability $s^{j'}F(B-u)h(1-s^2)$.
* Otherwise choose a smallest-by-incident-edge-count component $C$ of $B-u$, with $j'$ edges in $B$ from it to $u$. Then $1\le j'\le\lfloor t/2\rfloor$. There is an edge from $v$ to $C$ since $G-u$ is connected. Close all $j'$ edges, connect $C$ and $B-C$ internally, open $vu$ and one specified edge from $v$ to $C$. The probability is $s^{j'} F(C) F(B-C) h^2$. Both graphs on the right are connected as underlying graphs.

These alternatives for the three choices of $u$ are disjoint. The two open components uniquely determine their nonempty separating edge set in $B$, and distinct neighbours of $v$ are nonadjacent, so no such edge can be incident to both choices.

Divide each contribution by the proposed bound in (1). The first is at least $h(1-s^2)s^{j'}R^{3-j'}/a^2$, since $D(B)=D(G)$ and $D(B-u)=D(B)-3+j'$. The second is at least $h^2 s^{j'}R^{3-j'}/a^2$, since the two deficits sum to $D(B)+j'$. Both are bounded below by $h(1-s^2)s^t R^{3-t}/a^2$ using $R/s>1+s$. Thus it suffices that
$$
 a^2\le a(1-s^3)+h(1-s^2)\sum_{t=3}^5 s^t R^{3-t}.
$$
The margin exceeds $.0009$. This proves (1).

## Applying (1)

For $142\le q\le156$ take Pei's parameters $K=2.308755$, $c=.0002$, $\alpha=1-1/q$, and
$$
 \beta_0=2\alpha(\log K+c),\qquad x=e^{\beta_0},\qquad
 u=1+(x-1)/q,\qquad y=x/u .
$$
Pei verifies $K\ge \exp(\kappa_3)$ in the proof of Theorem 1.4. For **each** of these fifteen integers,
$$
 y^3/q<a,\qquad R<y,\qquad R<s^2xu . \tag{2}
$$
The factor $u$ in the last comparison is useful and will be retained.

At $\beta_0$ in a finite free box let $A$ be a possible connected zero-colour component of the origin, with the graph notation above, $m=2D$ lattice boundary edges and $j\le m$ edges to the rest of the box. Its probability is at most
$$
 (y^3/q)^N y^{-m/2}u^{-j}.
$$
Indeed the restricted partition function is at most $x^i Z_{\rm out}$. The full one is at least $q^N u^{i+j}Z_{\rm out}$ by expanding edge factors with independent uniform colours on $A$ and on the exterior FK clusters. Any $k$ requested equalities cost at worst $q^{-k}$. This is the first comparison in Pei's Proposition 7.1.

In independent percolation on the same box, the probability that $A$ is exactly the origin cluster is $F(G)s^j$. By (1) the Potts probability divided by this is bounded by
$$
 \frac{a}{R^3}\left(\frac{y^3}{qa}\right)^N
 \left(\frac R y\right)^{(m-j)/2}
 \left(\frac R {s^2xu}\right)^{j/2}.
$$
The last two factors are at most one. Sum over the disjoint percolation events with $N\ge r+1$ and over the $q$ possible colours. In the Edwards–Sokal coupling an open path to graph distance $r$ requires such a monochromatic component. Thus free FK one-arm probabilities decay exponentially uniformly through $\beta_0$, using FK monotonicity for smaller couplings.

## Checking the high-coupling hypotheses

I use the **high-coupling part of the proof** of Proposition 7.1, which after the heading for $\beta\ge\beta_0$ only needs the cut bound, $K,c$, and (7)–(8) there. I do not invoke the proposition with its original low-coupling hypotheses. Take
$$
 m_0=180000,\qquad \rho=.0081,\qquad \gamma=.8 .
$$
Then $\rho>1/q+.001\alpha$ and $4e\exp(-(1-\gamma)cm_0)<1$. Further
$$
 \rho\left(1+\tfrac23\sqrt{m_0/6}\right)
 +\sum_{m\ge m_0}(m/6)^{3/2} e^{-\gamma c m}<.96.
$$
Bound the sum by its first term divided by $1-\exp[-\gamma c+3/(2m_0)]$, using $\log(1+z)\le z$. Thus that argument supplies exponential decay of free FK one-arm probabilities also at all $\beta\ge\beta_0$ where wired percolation probability is at most $.001$. Specifically, compatible oriented boundaries cost at most $K^{-m}e^{-cm}$ by (9) there, the finite and infinite cut bounds exclude infinite zero-colour components by the hole-volume estimate (8), and the filled component then has an exponentially suppressed outer cut if it reaches distance $r$.

Together the two estimates give the input to the cited Lemma 2.1 just as in Pei's proof of Theorem 1.4. Hence at the transition the normalized spontaneous magnetization is at least $.001$, the free FK state has exponentially decaying connectivity, and the pressure has distinct one-sided derivatives. No conclusion for $3\le q\le141$ follows here.

## Reproduction

Run **python -B -X utf8 check.py** from this directory with the Python 3 standard library. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
