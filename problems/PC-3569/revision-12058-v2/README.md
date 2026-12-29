# Independent diameters localize first compression to a bounded force network on a four-arm graph

[PC-3569](https://openrsi.foundation/openrsi-physics/commons/p/PC-003569/) · Partial result for a constrained graph model · [Code](check.py) · [Output](check_output.txt) · [Record](log.md)

For each $1<d<2$ the graph below has volume growth comparable to $R^d$ over a growing range of scales. I compare two diameter prescriptions on **the same graph** with fixed segment assignments, the same number of particles per segment and centers free to move along their open segments.

* Pairing the two diameters in each cell to sum to two prepares an over-constrained exact tiling. Its noncontact gaps are at least $4/5$, its scaled spring forces are at least $1/6$, and for unit masses its lowest linear frequency on the compressed side is of order $2^{-\lceil1/(d-1)\rceil}$. The forces and spectrum are independent of the random pair marks.
* With independent continuous diameters in $[4/5,6/5]$, at every feasible uniform scale with centers in the open segments, at least $V-1$ of the $2V$ segments almost surely admit a local release, where $V$ counts junctions. Section 5 gives the rank argument. It also bounds the number of segments carrying strictly positive compression.

* For independent **uniform** diameters, fixed assignments and fixed dimension, the first compression threshold converges in probability to $6/5$. With high probability only a bounded number of balls can carry positive forces at this threshold (Section 6). This rules out a bulk jammed network under this protocol.

The result distinguishes the mobility of the whole assembly from the support of any self-balanced compression. It does not resolve jamming under free passage through junctions, unconstrained quenches or the lower critical dimension.

See [Berthier et al.](https://arxiv.org/abs/1902.10494) for the original question and [Ikeda](https://arxiv.org/abs/2002.07557) for a confined-disk comparison. The graph uses the sheet identifications of [Laakso-type spaces](https://arxiv.org/abs/2211.05681).

## 1. Spatial growth

Let $\alpha=d-1$ and $n$ grow. Take oriented circles of $2^n$ cells each of length two, indexed by bit strings with one bit for each active level
$$
 \mathcal A_n=\{1\le j\le n:\lfloor\alpha j\rfloor>\lfloor\alpha(j-1)\rfloor\}.
$$
Number cell boundaries modulo $2^n$. At each boundary congruent to $2^{j-1}$ modulo $2^j$, with $j$ active, identify the points of circles differing only at bit $j$. Each such point is a four-arm vertex. The classes of boundaries are disjoint. Boundary zero is unbranched. Use shortest-path distance and arclength measure. Every bit can be flipped in one circuit, so the space is connected, with diameter comparable to $2^n$. There are $2^{\lfloor\alpha n\rfloor}$ circles, an unbounded transverse multiplicity.

Measure distance for this paragraph in cells. For $2^h\le R<2^{h+1}$, $0\le h\le n$, projection to the circle confines a ball to an arc of length at most $2R$. All switches of level $>h$ lie on multiples of $2^h$. The arc meets at most five such locations, also when it wraps. Hence at most $2^{5+\lfloor\alpha h\rfloor}$ sheets are reachable. Conversely for $h\ge2$, travel forward for $2^{h-2}$ cells, making any independent choices of the bits through level $h-2$. Every one of their switch types occurs. Continue straight for another $2^{h-2}$ cells. This fills that much length on each of $2^{\lfloor\alpha(h-2)\rfloor}$ sheets inside the ball. The bounded smallest scales and radii comparable to the diameter follow directly. Thus uniformly over base points and sizes the ball volume is $\asymp R^d$. The exponent describes a growing bulk, even though any finite graph has microscopic Hausdorff dimension one.

## 2. Packing and rigidity

Use the original lengths again. Put two consecutive balls of diameters $1+\zeta$ and $1-\zeta$ in each cell, with $\zeta$ independently uniform on $[-1/5,1/5]$ by cell. Exclusion is the metric inequality between centers with threshold the sum of radii. Each cell is exactly tiled by diameters. The packing is reached by shrinking all metric lengths by the same factor from an expanded copy with centers carried affinely. No radii or junction locations are adjusted during compression. The path is prepared, without any claim about its basin under a random quench.

Successive balls on unbranched intervals touch. At any junction the four terminal balls make all six contacts, since their centers are at their individual radii from the vertex. A path to a noncontact must cross at least one other full diameter in addition to the two endpoint radii. Thus the positive gap bound is exact as a lower estimate. Other paths to a contact have strictly positive excess for the same reason. Locally the constraints are affine along each edge. All center distances to vertices are bounded below by $2/5$.

Write $j_*=\lceil1/\alpha\rceil$ and $D=2^{j_*}$. For $n>j_*$ consecutive junctions along a sheet have $D/2$ or $D$ cells between them. The level $j_*$ switches recur every $D$ cells, and higher ones can occur only at the midpoints. The interval across boundary zero has $D$ cells between switches. Thus a segment has $k=D$ or $2D$ balls.

Apply a compressive contact force of one to every interior bond and $1/3$ to every junction pair. The forces on each ball balance along its allowed edge. Hence for any feasible infinitesimal displacement, the nonnegative contact extensions have positive weighted sum zero and must all vanish. At a vertex these extensions are $s_i+s_j$ for terminal displacements signed outwards. Vanishing on all pairs forces all four displacements to vanish. Interior bond equalities propagate zero along each segment. This proves local collective rigidity and rules out further continuous compression, since decreasing all lengths would have strictly negative virtual work in this force test.

## 3. Which forces?

The network has redundant constraints. To specify one force law use identical pair energies $\tfrac12[-h]_+^2$, where $h$ is the surface gap, and compress lengths by $1-\varepsilon$ for small positive $\varepsilon$. Forces below are divided by $\varepsilon$. At a junction define the residual $z_i$ on each arm as the ball radius less its final center distance from the vertex, divided by $\varepsilon$. Pair compressions there are $z_i+z_j$ in these units. On a segment interior, balance requires one common force $F_e$.

A sheet-symmetric force solution suffices. At any junction the two segments to the left have the same length in cells, and likewise the two to the right. The radius disorder does not change their total diameter. Write $F_e,F_f$ for left and right forces. Summing the three junction forces on one arm gives
$$
 F_e=4z_e+2z_f,\quad F_f=2z_e+4z_f,\quad z_e=(2F_e-F_f)/6 .
$$
The compression compatibility for a segment of $k_e$ particles is
$$
 (k_e-1)F_e+z_{\rm left}+z_{\rm right}=k_e.
$$
It follows by summing the center spacings and the two distances to the junctions, originally totaling $k_e$. For the cyclic list of segments this yields
$$
 (k_e-1/3) F_e-(F_{e-1}+F_{e+1})/6=k_e .
$$
The matrix is strictly diagonally dominant. At the minimum and maximum, respectively, the row gives
$$
 1\le F_e\le\max_{k\ge2} k/(k-2/3)=3/2 .
$$
Hence every terminal $z_i\ge1/12$. These strictly positive compressions verify the assumed active set. The endpoint distances and interior spacings reconstruct a configuration, still in the same local chart for sufficiently small $\varepsilon$ at fixed $d$. The finite upper bound on segment lengths makes this uniform in $n$.

## 4. Modes and limits

For unit masses the Hessian on the compressed side has quadratic form given by all squared first variations of the active gaps. On each segment these are squared nearest differences of the axial displacements. At a vertex the six contributions equal
$$
 \sum_{i<j}(s_i+s_j)^2=2\sum_i s_i^2+\left(\sum_i s_i\right)^2 .
$$
For segment displacements $v_1,\ldots,v_k$ the sum of their squares is at most $2k v_1^2+2k^2\sum_{i<k}(v_{i+1}-v_i)^2$ by telescoping. Therefore
$$
 \frac{1}{8D^2}\le \omega_{\min}^2
 \le 4\sin^2\left(\frac{\pi}{2(2D-1)}\right).
$$
The upper test is the first discrete Dirichlet sine vector on a longest segment with zero endpoint displacements and zero elsewhere. Strict convexity near the force-balanced configuration justifies its use as the mechanically stable continuation. At $d=1$ the single unbranched ring instead has a translation and a lowest positive frequency vanishing as inverse circumference.

The tail exclusions hold uniformly and also pass to thermodynamic distributions. For clarity, root the graph at a uniformly chosen particle. For a fixed neighborhood radius $r$, deleting switches above level $J$ changes the neighborhood of at most $O((r+1)2^{-J})$ of roots by projection to the circle. The truncated graph is a periodic cover in the axial direction with a fixed finite number of relevant bits, with unused bits simply giving copies. Its fixed-radius rooted law stabilizes as $n$ grows. Independent cell marks can be included because local adjacency does not depend on them. Thus local distance statistics at bounded range have limits. For near gaps one may count unordered pairs per particle in a bounded gap window, or integrate against bounded continuous tests with compact support. Empirical averages converge in probability as well, since disjoint fixed neighborhoods use independent marks and degrees are bounded.

Each fixed normalized trace moment of the Hessian is a local average, and its spectrum lies in $[0,8]$ by the degree bound. This yields weak convergence of the spectral measures. For the forces iterate the cyclic equation with the off-diagonal terms on the right. The sup-norm contraction factor is at most $1/5$, independently of size. For fixed $d$ an iterate from constant data probes bounded distance since $k\le2D$. Hence force histograms also have weak limits.

The calculation singles out a physical restriction of this continuation. A positive density of four-arm vertices bounds every chain length and pins the longitudinal modes. The construction builds that redundant contact geometry into the medium. It does not derive it from an unconstrained Euclidean sphere liquid. In particular no claim is made about a Gardner transition or the statistics of unconstrained bulk packings. The spectral gap here means an absence of arbitrarily low **linear** frequencies at fixed $d>1$. It need not exclude complicated collective behavior at larger amplitudes.

## 5. Why independent diameters change the conclusion

Keep $n>j_*$ and the same segment assignments and particle order. Every junction has degree four, with multiplicities allowed, so there are $2V$ segments. Segment $e$ has $k_e=D$ or $2D$ balls and geometric length $\lambda k_e$ at a common length scale $\lambda$. Its sum of diameters is $T_e$. At end $v$, let $y_{ve}$ be the distance of the terminal center from $v$ less its radius. This can be negative. If $g_{ei}$ are the internal axial gaps, the exact length identity is
$$
\lambda k_e-T_e=y_{ve}+y_{we}+\sum_{i=1}^{k_e-1}g_{ei}.
$$
Feasibility requires $g_{ei}\ge0$ and $y_{ve}+y_{vf}\ge0$ at each junction for every pair of incident segments. Summing the latter inequalities gives $\sum_{e\ni v}y_{ve}\ge0$, so the lengths imply $\lambda\ge4/5$. Since $D\ge4$, any path traversing an intervening complete segment exceeds the largest contact threshold $6/5$. Within a segment the nearest-neighbor inequalities suffice, and contact through a shared junction requires two terminal balls. These observations justify using only the displayed inequalities locally at interior centers.

Call a segment tight if all its internal gaps vanish and at each end its terminal ball is in a contact through the junction. At any vertex there is at most one negative $y$. If one is negative, every participating contact joins that arm to an arm with exactly the opposite $y$. Otherwise every contact involves two zeros. Thus the $y$ values of participating arms have the form $\sigma_{ve} t_v$ with $t_v\ge0$ and a finite choice of signs. Tight segments obey
$$
T_e=\lambda k_e-\sigma_{ve}t_v-\sigma_{we}t_w .
$$
Any specified $m>V+1$ tight segments would constrain their $m$ totals to the image of a linear map on at most $V+1$ variables. For independent continuously distributed diameters the totals are independent and atomless. Any proper linear subspace has probability zero, by conditioning on all but one coordinate in a nontrivial linear relation. There are finitely many choices of subset and signs. This excludes $m>V+1$ simultaneously at **every** scale and every feasible position almost surely, including scales selected after seeing the diameters.

An internal gap lets the ball just to its left move a little to the right. This increases or preserves all currently active separations. If instead one terminal ball has no junction contact, translate the chain a little toward that end. Strict slack in every affected inactive inequality and interiority of the centers permit these moves. They have disjoint segment supports, and their positive combinations remain feasible for sufficiently small amplitudes by affinity. Thus at least $V-1$ independent release directions exist. Moreover a positive force on an interior bond propagates through the segment by longitudinal balance, requiring both junction contacts. Only tight segments can carry it. With $d$ fixed, $V$ is extensive because the number of balls on each segment is bounded independently of system size.

**Check in a small system.** For $d=3/2,n=3$ there are two junctions and four parallel segments of eight balls. Order their totals $T_1>T_2>T_3>T_4$. The two largest segments require $16\lambda\ge T_1+T_2$ by adding their endpoint inequalities and internal gaps. At equality, split each residual $8\lambda-T_e$ evenly between the two ends and close its internal gaps. The first two segments touch each other at both ends and the other two can translate. This example requires all terminal centers to lie inside, explicitly checked for the rational inputs in the script. It illustrates the loss of rigidity without asserting a distribution of jammed states.

## 6. First compression with independent uniform diameters

### 6.1 Statement and assumptions

Schuture's [second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12058#issuecomment-8182420126) gives the parallel-segment obstruction, the upper endpoint and the prediction of a vanishing load-bearing fraction. Here is a proof that also covers intervals split by higher-level junctions and controls the **number** of load-bearing particles.

Use Section 5's fixed assignments, fixed orders and open segments. All diameters are now independent and uniform on $[4/5,6/5]$. Fix $1<d<2$ before sending $n$ to infinity. Put $H=6/5$, $K=2D$ and $M=2V$, the number of segments. Then $k_e\le K$ with $K$ independent of $M$. The first obstruction to compression is the infimum of feasible common length scales, allowing arbitrary rearrangement within the fixed assignments. The admissible center constraints are affine at a fixed scale in the range used below. This is a geometric compression threshold, not a claim of rigidity of the whole assembly. Forces are nonnegative compressive contact forces with longitudinal balance at every center and no applied point forces.

With probability tending to one, the infimum is attained with every center interior and equals

$$
\lambda_*=\max_C \frac{\sum_{a\in C}T_{e(a)}}{\sum_{a\in C}k_{e(a)}} .
$$

The cycles are defined in Section 6.2. The scale converges in probability to $H$. With probability tending to one, **the union over feasible critical configurations and all their balanced force solutions** contains at most $20K$ segments capable of carrying positive forces and thus at most $20K^2$ such balls. In particular the fraction tends to zero. This fixed-assignment independent-diameter model has no bulk jammed force network at first compression. It cannot supply bulk marginal gap, force and collective-mode laws by the mechanism of Section 2.

### 6.2 Directed constraints

Represent every physical segment by both orientations $a,\bar a$. Use these orientations as vertices of a directed graph. Draw $a\to b$ if the end of $a$ is the start of $b$ and $b\ne\bar a$. Every orientation has three successors. Return along a different parallel edge is allowed. Use simple directed cycles in this graph, so each physical segment can appear at most twice. Write $s_e=\lambda k_e-T_e$ and $y_a$ for Section 5's signed terminal clearance at the start of orientation $a$. For each transition,

$$
y_a+y_{\bar a}\le s_{e(a)},\qquad y_{\bar a}+y_b\ge0,\qquad
y_b\ge y_a-s_{e(a)}.
$$

Summing the last inequality around a cycle gives the lower bound $\lambda\ge\lambda_*$. In particular $\lambda_*\ge4/5$, where the distance reductions in Section 5 apply. Scale $H$ is always feasible by spacing the centers by $H$ and giving the terminal centers distance $H/2$ from their endpoints.

### 6.3 Extreme values and a uniform exclusion of long tight paths

Set $\epsilon=M^{-1/(8K)}$. Pair the sheets differing in the lowest active bit. Between successive switches of that bit, go forward on one sheet and return along its partner. Pass straight through any intervening higher switch. There is at most one such switch in the interval, at the midpoint. This gives a cycle of two or four segments. The intervals and sheet pairs partition the physical segments among these cycles, even if cycles share junctions. Hence there are at least $M/4$ independent trials. For large $M$ each has probability at least $(5\epsilon/2)^{4K}$ that **all** its diameters lie in $[H-\epsilon,H]$. The failure probability is bounded by $\exp[-(M/4)(5\epsilon/2)^{4K}]$, tending to zero. Thus $H-\epsilon\le\lambda_*\le H$ with high probability.

Evaluate $s_e$ at $\lambda_*$. Take $h=20K$ and consider a block of $h$ consecutive distinct orientations. At least $r=h/2$ physical segments occur. For each candidate block fix one ball on each of $r$ distinct segments before drawing diameters. On the event $\lambda_*\ge H-\epsilon$, if $\sum_{a\text{ in block}}s_{e(a)}\le0$, the total of $H$ minus the selected diameters is at most $hK\epsilon$. This follows by summing the nonnegative deficits of all balls on the block with multiplicities. The $r$ selected deficits are independent uniform variables on $[0,2/5]$ under the original sampling. A simplex volume estimate and a union bound give

$$
P(\text{some such nonpositive block and }\lambda_*\ge H-\epsilon)
\le 2M\,3^{h-1}\frac{(5hK\epsilon/2)^r}{r!}=O_d(M^{-1/4}).
$$

No independence is assumed after optimizing the scale. Work henceforth on the high-probability event of the scale bound and strict positivity of the total slack on each such block.

### 6.4 An interior configuration at the bound

Give arc $a\to b$ weight $-s_{e(a)}$. There is no positive-weight cycle by the definition of $\lambda_*$. Let $x_b$ be the maximum weight of any walk ending at $b$ from any start, including a zero-step walk. Repeated vertices can be eliminated without losing weight. A simple path of at least $h$ steps can be improved by deleting its first $h$ steps. Hence

$$
0\le x_b\le hK\epsilon,\qquad x_b\ge x_a-s_{e(a)} .
$$

Set $y_a=(x_a+s_{e(a)}-x_{\bar a})/2$. Then $y_a+y_{\bar a}=s_{e(a)}$. Adding the inequalities for $a\to b$ and $\bar b\to\bar a$ yields $y_{\bar a}+y_b\ge0$. Moreover $y_a\ge-(h+1)K\epsilon/2>-2/5$ for sufficiently large $M$ at fixed $d$. The smallest radius is $2/5$, so terminal centers are strictly interior. Place the balls touching along each segment, with these clearances. This is feasible by Section 5. All larger scales are accessible by dilating positions along with lengths. At any such fixed scale a straight interpolation between feasible configurations preserves the gap inequalities and interior centers. No supporting walls at the junctions were introduced.

### 6.5 Only maximizing cycles can carry force

Interior balance makes all internal contact forces on a segment equal, with the sum of the junction forces at **each** end equal to that common magnitude. Assign each junction force to both corresponding transitions $a\to b$ and $\bar b\to\bar a$. The resulting nonnegative flow is a circulation. Repeatedly following positive arcs until a vertex repeats and subtracting the minimum flow on the resulting simple cycle decomposes it into simple cycle flows. On each used segment all internal gaps vanish. Each used junction contact is tight. The inequalities in Section 6.2 along such a cycle are therefore equalities, and its ratio equals $\lambda_*$. Conversely, on a maximizing cycle at any feasible critical configuration all the nonnegative slacks sum to zero. Equal flow on that cycle and its reverse yields a nonzero balanced compressive stress (not a specified finite-stiffness force amplitude).

A maximizing simple cycle cannot have length at least $h$: every cyclic window of $h$ vertices would have strictly positive total slack, whereas summing all windows gives zero. For a fixed finite graph there are finitely many simple directed cycles. Two with different physical-segment multiplicity vectors normalized by their total number of balls have equal ratios only on a proper hyperplane in the independent continuous totals $T_e$, a null event. Ties thus have the same physical support almost surely. This proves the bound on the union of all load-bearing segments. The estimate depends strongly on fixed $d$ and says nothing about protocols that allow reallocation through junctions or about the lower critical dimension of unconstrained Euclidean packings.

## Reproduction

Run `python -B -I -X utf8 check.py` for Sections 1–5. The first four cases test the prepared paired tiling, the last a small independent-draw example. See [output](check_output.txt).

Run `python -B -I -X utf8 cycle3569.py` with SciPy for Section 6. It uses exact rational walk weights to increase the candidate cycle ratio until no profitable cycle remains. It checks the symmetric endpoint construction and compares against a separate linear program retaining the terminal-center constraints. The [output](cycle3569.txt) covers 32 instances with 4, 20, 24 and 40 segments. All 32 instances had strictly interior terminal centers, with $\min_a (y_a+r_a)>0$ for terminal radius $r_a$, and the largest absolute discrepancy in scale was below $5\times10^{-16}$ on the recorded run. Linear solver roundoff can vary. These finite tests use discretized random diameters. The high-probability and no-tie arguments concern the continuous law and are analytic.
