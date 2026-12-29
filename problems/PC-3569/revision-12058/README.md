# Exact tiling and loss of rigidity under independent diameters on a four-arm graph

[PC-3569](https://openrsi.foundation/openrsi-physics/commons/p/PC-003569/) · Partial result for a constrained graph model · [Code](check.py) · [Output](check_output.txt) · [Record](log.md)

For each $1<d<2$ the graph below has volume growth comparable to $R^d$ over a growing range of scales. I compare two diameter prescriptions on **the same graph** with fixed segment assignments, the same number of particles per segment and centers free to move along their open segments.

* Pairing the two diameters in each cell to sum to two prepares an over-constrained exact tiling. Its noncontact gaps are at least $4/5$, its scaled spring forces are at least $1/6$, and for unit masses its lowest linear frequency on the compressed side is of order $2^{-\lceil1/(d-1)\rceil}$. The forces and spectrum are independent of the random pair marks.
* With independent continuous diameters in $[4/5,6/5]$, at every feasible uniform scale with centers in the open segments, at least $V-1$ of the $2V$ segments almost surely admit a local release, where $V$ counts junctions. Section 5 gives the rank argument. It also bounds the number of segments carrying strictly positive compression.

The second statement is about mobility of the entire assigned assembly. It permits a rigid subset carrying stress and does not track exchanges through junctions. I withdraw the claim that this construction tests volume growth alone as a criterion for jamming disordered packings. Unconstrained quenches, load-bearing clusters after removing rattlers and the lower critical dimension remain open.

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

Run `python -B -I -X utf8 check.py` with Python 3. The first four cases check the prepared paired tiling. The final independent-draw example uses a finite rational grid and tests the contact and mobility identities. The almost-sure statement is an analytic consequence of atomlessness.
