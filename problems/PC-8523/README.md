# A logarithmic resistance gain over the pivotal count in critical planar FK clusters

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8523](https://openrsi.foundation/openrsi-physics/commons/p/PC-008523/). Related threads include [#3622](https://github.com/OpenRSI-Foundation/physics-commons/issues/3622).

## Statement

Consider the ordinary critical square-lattice random-cluster model $1\le q<4$ in a square of side $N$ with free boundary, unit conductance on open edges. Let $\alpha(r,R)$ be the whole-plane alternating four-arm probability on square annuli and write $\alpha(R)=\alpha(r_0,R)$ for fixed sufficiently large constant $r_0$. There are $c,p>0$ such that for all large $N$, with probability at least $p$, there is a left-right open crossing and **every** pair of connected vertices on the two opposite sides has effective resistance at least
$$
                       c N^2\alpha(N)\log N .                       \tag{1}
$$
In particular this applies to FK-Ising. Any deterministic divisor $q_N^{\rm res}$ giving tight maximum rescaled resistance diameter over clusters of diameter at least half the side must be at least of this order up to a constant. Dividing by the bulk pivotal count scale $N^2\alpha(N)$ would fail. The result does not give tightness at the lower bound, convergence, or identification of a CLE metric.

The graph is the original open graph as required after [challenge #3622](https://github.com/OpenRSI-Foundation/physics-commons/issues/3622). For context see the [CLE metric approximation problem](https://arxiv.org/abs/2507.15589), [canonical diffusion](https://arxiv.org/abs/2512.04807) and [triangular percolation convergence](https://arxiv.org/abs/2604.14122). Unlike a count of individual pivotal edges, the argument counts minimal **pairs** of edges cutting all left-right paths. A surrounding short cycle prevents charging a given edge at widely different scales.

## Planar inputs

I use the RSW bounds, mixing (2.4), separation and quasi-multiplicativity in Propositions 6.2–6.3, and the estimate of Proposition 6.8 in [Duminil-Copin, Manolescu and Tassion](https://arxiv.org/pdf/2007.14707). In particular for some $\epsilon>0$,
$$
              \alpha(r,R)\ge c(r/R)^{2-\epsilon}.                  \tag{2}
$$
No numerical FK arm exponent is needed. I use the separated-arm gluing by disjoint tubes of [Chelkak, Duminil-Copin and Hongler, proof of Proposition 5.4](https://arxiv.org/pdf/1312.7785), as in the general $q$ separation argument cited above. Here are the conventions for using these inputs.

* Events inside a square with a fixed-factor buffer are comparable in probability to the whole-plane ones uniformly in the induced boundary condition. Thus upper estimates multiply for a bounded number of disjoint buffered boxes and nested annuli separated by constant factors. For nested annuli expose the outer event first and then use the spatial Markov property in the buffered interior. This avoids conditioning an outer annulus on arbitrary connections through its hole. Radii within constant factors can be omitted at constant cost by RSW and quasi-multiplicativity.
* For lower estimates choose separated arms with landing extensions at both radii as in the cited gluing argument. At fixed-factor cost one can extend these into four prescribed alternating disjoint corridors of widths comparable to the respective radii. Indeed in a spare comparable collar route the separated tips in cyclic order to the prescribed sectors, using disjoint tubes and the endpoint extensions. There is uniform room by separation, using the disjoint tube step of CDH Proposition 5.4. Farther on one uses crossing rectangles with transverse overlaps, with aspect ratios bounded. For the same color use positive association within each such corridor conditional on its exterior, with the RSW bound uniform in exterior wiring. Opposite-color continuations use disjoint tubes. In particular no mixed primal-dual FKG inequality is being assumed. Fixed microscopic connections cost a constant by finite energy.

## Two gates

Take $s$ between a large constant and $N/10000$. Put centers $z$ in the middle quarter of the square, on a grid of spacing $200s$. Around each take two squares of radius $s/10$ at $z\pm(0,4s)$, with integer rounding. Use horizontal candidate edges $e,f$ in these upper and lower squares respectively. A successful pair has all the following properties.

1. Both edges are open. A left-right path is possible using either alone of the two, but deleting both destroys all left-right connections.
2. Each edge lies on an open cycle inside the square of radius $16s$ about $z$.
3. Each edge has alternating arms to distance $s$ around it. There are alternating arms about $z$ from $64s$ to $N/8$.

For each fixed candidate pair the success probability is at least
$$
                  c\,\alpha(s)^2 \alpha(s,N).                      \tag{3}
$$
Here is the crossing construction in detail. Require separated alternating arms on the two annuli about the gates, from microscopic radius to $s$, and on the annulus about $z$ from $64s$ to $N/8$. Their probabilities multiply up to constants by first testing the large outer annulus and then the well-buffered small boxes. Choose the microscopic connections so the primal arms leave opposite endpoints of the open edge towards left and right, and the dual closed-edge arms leave the two dual endpoints towards up and down. Thus the dual barrier has one open-edge interruption at the gate.

In coordinates centered at $z$ in units of $s$, extend both gates' left and right primal arms along horizontal tracks near heights $4,-4$ to common vertical primal crossbars near abscissae $-9,9$, spanning heights $-6$ through $6$. Require a horizontal primal continuation from each crossbar near height zero to the corresponding outer primal arm and on to its side of the large square. Connect the inner dual tips of the two gates vertically near abscissa zero. The upper and lower dual tips continue along the same axis through the outer dual arms to the top and bottom boundaries. All the interpolations into the outer annulus can be made within the four axial sectors beyond the tracks. The outer endpoint extensions to the sides have bounded aspect ratio since $z$ is central. The corridors can have fixed positive width in these units away from the arm annuli, for example at scale $s/20$ along the straight tracks. At same-color junctions extend tracks across the full width of the transverse corridor to force intersection. The cost of these extensions is bounded below by a constant by the planar inputs.

The resulting top-bottom dual barrier crosses only the two selected open edges and precludes a bypass. The two transverse tracks and crossbars give a primal cycle through both gates within the stated box. For instance join points on the two crossbars by paths via the upper and lower tracks. Each track uses its gate because its two arms do not connect across the dual barrier without that edge in the track. The symmetric difference decomposes into cycles, with both gates present, and any cycle containing one must contain the other by parity of intersections with the barrier. This proves (3).

## Pair abundance and matching

Write $P=\alpha(s,N)$, $L=s^2\alpha(s)$, and $A_z$ for the large annulus event in condition 3. We have $\Pr(A_z)\asymp P$. Conditional on $A_z$, let $Z$ count successful pairs at $z$ and $W$ be the sum of squared degrees in the bipartite graph of these pairs. Then
$$
 \mathbb E[Z\mid A_z]\ge cL^2,\qquad
 \mathbb E[Z^2\mid A_z]\le C L^4,\qquad
 \mathbb E[W\mid A_z]\le C L^3.                                  \tag{4}
$$
Indeed (3) gives the first inequality. In either gate square the number of edges having four arms to $s$ has first and second moments at most $CL$ and $CL^2$, uniformly given the exterior of a buffered box around that square. To see the second, for edge separation $r$ the joint probability is at most
$$
 C\alpha(r)^2\alpha(r,s)\le C'\alpha(s)\alpha(r)
$$
by requiring two inner events to $r/10$ and a surrounding event outside $3r$ (adjust constants at bounded ratios). The sum over dyadic $r\le s$ of $r^2\alpha(r)$ is at most $Cs^2\alpha(s)$ by (2) and quasi-multiplicativity. Coincident edges cost at most the first moment, absorbed since $L$ is bounded below. For the two gate counts $X,Y$ these estimates multiply by conditioning since their buffered boxes are disjoint and inside the hole of $A_z$. Use $Z^2\le X^2Y^2$ and $W\le XY(X+Y)$.

By the second moment method and Markov's inequality, conditionally with probability at least a constant, $Z\ge cL^2$ and $W\le CL^3$ simultaneously. A maximal matching of size $m$ has endpoints covering every pair, so $Z\le\sqrt{2mW}$. Consequently with unconditional probability at least $cP$ the box supplies at least $cL$ disjoint two-edge cuts. Call a box good if it supplies this many via successful pairs.

Let $T$ count good boxes at this scale. Its mean is at least $c(N/s)^2P$, and its second moment at most $C((N/s)^2P)^2$. For the latter simply dominate by the count of $A_z$. At center separation $r$ the double-event cost is at most $CP\alpha(s,r)$ by the same two-inner and one-outer annuli argument (at $r=O(s)$ use $CP$). Sum over dyadic distances using
$\sum (r/s)^2\alpha(s,r)\le C(N/s)^2 P$ from (2). The diagonal is absorbed by (2) as well. With probability bounded below there are therefore at least
$$
                c(N/s)^2 P L\ \ge\ c' N^2\alpha(N)
$$
edge-disjoint two-edge cuts, since different boxes at that scale use disjoint candidate sets.

## Adding the scales

Take scales in geometric progression of ratio 100. A chosen edge at scale $s$ cannot belong to a successful pair at any larger listed scale $t$. Indeed on the cycle from condition 2 it can be bypassed within diameter $32s$ in sup norm. Its partner at scale $t$ is at least $7t$ away. The left-right path using only this edge of the larger pair could then avoid both edges by the bypass, a contradiction.

Of the order $\log N$ scales, a positive fraction reach the preceding lower count with probability bounded below. This follows just by expectation and boundedness of the successful fraction, without independence. In particular the square is crossed on that event. A unit flow between any connected left and right vertices has energy at least $1/2$ on each disjoint cut by Cauchy-Schwarz and conservation (use the left reachable set after deletion). Summation and Thomson's principle give (1). If the ratio of a proposed deterministic divisor to the right-hand scale tended to zero along any subsequence, tightness of the stated maximum would fail by this fixed positive probability. The argument obtains no upper bound of comparable order.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 with the standard library. See the [script](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The finite checks cover only the indicated steps.
