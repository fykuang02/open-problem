# PC-2960 · Vertex selection for periodic measures of maximal entropy

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002960/) · [Peled and Spinka](https://arxiv.org/abs/2010.03177)

## Result and scope

For all large enough $d$, every finite-period maximal-entropy Gibbs measure of $Q_4$ homomorphisms on $\mathbb Z^d$ splits over **vertex** labels $P$ into finite-period maximal-entropy Gibbs measures satisfying

$$
\sup_x \Pr(\sigma_x\notin P(x))\le \exp(-c\sqrt d/\log^2 d). \tag{1}
$$

The label is a tail function of the configuration, with the natural translation action. Each vertex label occurs for some measure. Even the distribution on the four-choice sublattice in a labelled measure is close to uniform, so periodic maximal-entropy face order is impossible. Here finite period means invariance under some finite-index subgroup, with no bound on the index.

This classifies the pattern type for the periodic maximal-entropy question. It leaves open uniqueness and DLR extremality within a label and the question about arbitrary extremal Gibbs states. In particular, selecting the label does not establish tail triviality.

## 1. A transfer inequality with no period loss

Write $h$ for the per-site limiting log count in free boxes. Set $\ell=8$, $m=32$, $N=m^d$. Tile space with reflected translates of $[0,\ell]^d$, sharing faces. Let $E$ be a tile event invariant under coordinate reversals in this cube. Let $Z_m(E^*)$ count torus configurations satisfying it on every tile. For a periodic measure $\mu$ of entropy $h$, any grid origin and any finite set $J$ of tiles,

$$
\mu(E\text{ on }J)\le
\left[ Z_m(E^*)^{(\ell/m)^d}\exp(-h\ell^d)\right]^{|J|}. \tag{2}
$$

Here and below grid translations transport the observable. We use the unnormalized chessboard estimate and side comparison of [Hadas and Peled, Sec. 12, Proposition 12.1 and Lemma 12.3](https://arxiv.org/pdf/2603.27144). Their site-reflection proof applies to symmetric nearest-neighbor weights. Indeed conditioning on the two reflecting planes factors the two halves, with identical weights after reflection, giving the same Cauchy-Schwarz inequality. In the comparison along one direction the slab matrix for a tile thickness is followed by its transpose, so the trace comparison for powers of a positive semidefinite matrix still applies, including for zero weights. Thus on a torus of side $L\ge m$ divisible by $2\ell$, the normalized joint bound is the right side of (2) with $h$ replaced by $h_L=L^{-d}\log Z_L$.

To transfer, take a cube $[0,R]^d$, $R$ a multiple of $2\ell$, positioned at the grid origin. Pack $k_R=\Theta(R^d)$ disjoint translates of the tile family $J$ inside, translating by common periods of $\mu$ and the grid, with spacing fixed for the given $J,\mu$. Give each occurrence of the joint event a factor $1+t$, $t>0$. The log weighted count is at least

$$
h R^d+o(R^d)+k_R\mu(E\text{ on }J)\log(1+t)
$$

by the entropy inequality. The largest weighted class of configurations with identical boundary spins loses only $O_d(R^{d-1})$ in log count. Place independent choices from that class in the $2^d$ reflected cubes forming the torus of side $2R$, reflecting the marks as well. They glue injectively since spins on shared faces agree. This construction at $t=0$, together with restriction to a free box, gives $h_{2R}\to h$. For $t>0$ expand the product of the factors $1+t\,1_{\{\text{joint event}\}}$ on this torus. Using the finite chessboard bound for each term gives at most

$$
Z_{2R}(1+t\alpha_{2R}^{|J|})^{2^d k_R},\qquad
\alpha_L=Z_m(E^*)^{(\ell/m)^d}e^{-h_L\ell^d}.
$$

Compare the two log bounds, divide by $2^d k_R$ after multiplication of the cube lower bound by $2^d$, then let $R\to\infty$ and $t\downarrow0$. This proves (2) at the specified sites, even if their orbit in a period cell is very small.

## 2. Torus pressure and selected defects

Use [Jenssen and Keevash, *Homomorphisms from the torus*](https://people.maths.ox.ac.uk/keevash/papers/ToriJournal.pdf), hereafter JK. Their dimension $n$ is our $d$, their degree is $D=2d$. The limit throughout this section has fixed $m$. By Theorem 1.2 and Definition 3.4 the uniform torus law is within $\exp(-\Omega(N/d^2))$ in TV of a law selecting a dominant pattern with weights $\Xi_P$, then compatible polymers with product activities $w_P$ normalized by $\Xi_P$. Their union is the set of defects from $P$. Off that union and its neighbors the remaining labels are independent uniform choices within $P$, conditionally on the polymers and their local decorations.

In JK Lemma 10.2, $\delta=1/2$ throughout. A vertex singleton can be changed to six distance-two colors, each compatible with two of the four opposite choices. Changing a site on the four-choice side alone is impossible. For a face, four outside colors on either side each see one of the two opposite choices. Thus the first term per site in $\log\Xi_P$ is $3\cdot4^{-d}$ for vertices and $2\cdot4^{-d}$ for faces. Lemma 10.2 with $t=2$ bounds the remaining terms by $O(d^2 16^{-d})$ per site. In particular the total probability of a face selection is at most $\exp(-c N4^{-d})$. Theorem 1.4 with $k=2$ gives

$$
N^{-1}\log Z_m=\log 2+3\cdot4^{-d}+O(d^2 16^{-d}).
$$

The same expression bounds $h$ from below up to the stated error. Start with a vertex pattern and allow singleton changes only on its singleton side, away from the box boundary, separated by graph distance greater than two. The choices multiply, each with relative weight $z=6\cdot 4^{-d}$. In the associated exclusion graph of degree $O(d^2)$, adding one vertex multiplies the partition function by at least $1+z(1-O(d^2)z)$ since every neighbor has occupation probability at most $z$. Taking the limit proves the lower bound. Thus in (2) the torus pressure excess costs only $O(d^2 2^{-d})$ in the log per tile.

We also need a sparse joint estimate. Write $M$ for all tile centers on the torus, $K=|M|=N/8^d$. Under any fixed pattern polymer law, for the defect set $S$,

$$
\Pr(|S\cap M|\ge K/2)\le e^{-c K\sqrt d/\log^2 d}. \tag{3}
$$

Indeed JK (10.1) and (10.3) give, for each site $v$,

$$
\sum_{\gamma\ni v} w_P(\gamma)e^{g(\gamma)}\le D^{-3},
\qquad
g(\gamma)\ge c\, |N(\gamma)|/(\sqrt D\log^2 D).
$$

Here $N(\gamma)$ is the open neighborhood union. Distinct centers have disjoint neighborhoods, so $g(\gamma)\ge s|\gamma\cap M|$ with $s=c'\sqrt d/\log^2 d$. Expand the exponential moment of $|S\cap M|$ as a product over selected polymers of $1+(e^{s|\gamma\cap M|}-1)$. The probability of containing a specified family is at most the product of its activities, by deleting those polymers. Hence the moment is at most $\exp(KD^{-3})$, proving (3).

## 3. Tiles that determine their pattern

In a tile use the strict interior $\{1,\ldots,7\}^d$ and the $2d$ face interiors obtained by fixing one coordinate to 0 or 8 and keeping the others strict. Call the tile good when for a **vertex** pattern $P$ the empirical distribution on each parity of each test set is within TV $1/100$ of the uniform distribution on the assigned set. Different vertex patterns have TV separation at least $1/2$ on at least one parity. Thus the label is unique, and good neighboring tiles agree by the common face. Good tiles shifted from each other by one lattice step agree as well. Their interiors overlap on a fraction $6/7+o(1)$ of each parity, so the TV difference of empirical laws is at most $1/7+o(1)$.

Under a selected vertex pattern, except with probability $\exp(-\Omega(K 5^d/d))$, fewer than $K/2$ tiles fail its tests. Indeed JK Theorem 11.1 applied to $t=(5/8)^d$ shows that $|S|\le K5^d$ outside that error. This $t$ exceeds $CD2^{-D}$ for all large $d$. At most $(2d+1)K5^d$ sites are then in the decorated region. Each test set has at least $7^{d-1}/3$ sites per parity, and any site occurs in at most two test sets across all tiles. Thus fewer than $K/8$ tiles can have even one tested parity set contaminated in more than a $1/1000$ fraction. At every remaining tile, conditional on decorations, failure has probability at most $C d\exp(-c 7^{d-1})$ by the bounded independent color counts. The tiles split by checkerboard parity of the tile indices into two families with disjoint test sets within each family. A union bound over subsets (at most $2^K$) in either family gives the assertion.

For $E$ take first the event of a bad tile. Disseminating it forces the preceding large deviation, a face selection, or the TV error. Next take $E$ to mean bad **or** good with center violating the tile label. Dissemination additionally allows (3). Both events are reflection invariant. In (2) the torus probability is raised to power $1/K$ per tile, and $N4^{-d}/K=2^d$. Including the pressure error gives, uniformly over any periodic maximal-entropy law,

$$
\Pr(\text{all tiles in }J\text{ bad})\le e^{-c 2^d |J|},\qquad
\Pr(\text{bad or center violates label})\le e^{-c\sqrt d/\log^2 d}. \tag{4}
$$

## 4. A common label at infinity

In each two-dimensional plane of tile indices parallel to the first two axes, there is almost surely a unique infinite nearest-neighbor good cluster. A specified tile misses it with probability $O(e^{-c 2^d})$. Here are details to avoid an independence assumption. Write $\rho=e^{-c2^d}$. For a good origin with finite cluster its exterior boundary supplies a surrounding bad circuit with diagonal steps allowed. This follows by tracing the outer perimeter of the union of closed unit squares about the cluster and taking the adjacent exterior squares. The number of connected surrounding sets of size $j$ is at most $C(j+1)^2 8^{2j}$ by rooting within distance $O(j)$ and tracing a spanning tree. Their probabilities are bounded by $\rho^j$. For almost sure existence and uniqueness, in square annuli of radii $r,2r$ use good circuits and connect successive circuits by good radial crossings spanning radii $r/2,5r$, at dyadic $r$. Failure forces a diagonally connected bad path of length $\Omega(r)$ starting within distance $O(r)$ by planar site duality (trace the boundary of the reachable squares as above). These probabilities are summable. The linked circuits meet every unbounded nearest-neighbor path.

The same argument works simultaneously in two corresponding planes, calling an index usable when both tiles are good. The joint bound for $j$ failures becomes $(2\sqrt\rho)^j$ by assigning each failure to one plane and using the larger subfamily. Apply this to adjacent parallel planes, then to grids with origins differing by a unit vector. The common infinite cluster of usable indices forces equality of the two infinite labels, by the face and overlap tests. Countably many such comparisons establish a single label $P$ for all planes and grids. It is determined by circuits arbitrarily far out and transforms covariantly under translations.

Condition on each positive-mass label. The components remain Gibbs by tail measurability, periodic by intersecting the period group with the parity-preserving subgroup, and of entropy $h$ by affinity under a finite mixture and the upper bound $h$. Reapply (4) **to each component** and center a tile at any prescribed site. Outside the exceptional events in (4) and the probability of missing the infinite cluster the spin obeys $P$. This proves (1).

The conditional law at a four-choice site given that all its neighbors equal the assigned singleton is uniform on those four choices by the Gibbs rule. The omitted probability is at most $2d$ times (1). A face pattern permits only two of those four at most. In a mixture, summing the two failure probabilities at any specified even and odd sites therefore gives at least $1/2-o(1)$ for every proposed face assignment.

For existence, take a subsequential local limit of the uniform torus measures as the side tends to infinity through multiples of $2\ell$. The local Gibbs rule passes to the limit and entropy is $h$ by bounding torus entropy above by the sum of the entropies of disjoint fixed boxes plus the vanishing remainder fraction, then taking box sizes to infinity. One positive-mass label suffices, since target automorphisms and odd lattice translation act transitively on vertex labels.

## Verification

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The finite test enumerates dominant assignments, checks the two singleton coefficients without class formulas and verifies the separation of the empirical tests. The infinite-volume conclusions use the arguments above.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
