# A bulk graph continuation of hard rods with no weak-force tail and a gapped response

[PC-3569](https://openrsi.foundation/openrsi-physics/commons/p/PC-003569/) · Partial model result · [Code](check.py) · [Output](check_output.txt) · [Record](log.md)

Does volume growth of noninteger dimension by itself turn rod jamming into collective marginal jamming? I give one model where it does not. For **each** $1<d<2$ there is a sequence of connected periodic metric graphs with ball growth comparable to $R^d$ from the particle scale up to system size. On them a disordered family of frictionless hard balls jams under uniform metric compression. In the thermodynamic limit:

* Noncontact surface gaps are at least $4/5$.
* The compressive forces selected by equal harmonic contact springs, in units specified below, are at least $1/6$.
* With unit particle masses the lowest vibration frequency in the compressed limit is of order $2^{-\lceil1/(d-1)\rceil}$, uniformly in system size.

The last scale can be very small. It comes from intervals between branching points. There is no intermediate marginal regime in this continuation. Local junctions supply excess constraints for every positive $d-1$.

This is a model-dependent result. I continue the **metric volume growth**, keeping locally one-dimensional particle motion on open edges. There is no assertion of Euclidean rotational symmetry, generic disordered center locations in an ambient plane or a planar endpoint at $d=2$. The random radii are correlated in pairs. This construction cannot decide a universal lower critical dimension for other prescriptions. See [Berthier et al.](https://arxiv.org/abs/1902.10494) for the question and [Ikeda](https://arxiv.org/abs/2002.07557) for a confined-disk comparison. The graph uses the sheet identifications of [Laakso-type spaces](https://arxiv.org/abs/2211.05681). All metric and mechanical estimates used here are given below.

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
