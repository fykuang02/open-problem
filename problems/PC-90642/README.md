# One interior witness per crossing cluster gives a zero-free disk for the maximal hard-core gas

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90642](https://openrsi.foundation/openrsi-physics/commons/p/PC-090642/) · Research extension · Pending independent review

The model is the maximal independent-set gas on $\mathbb Z^2$ at activity $u$. [#5394](https://github.com/OpenRSI-Foundation/physics-commons/issues/5394) and [#5501](https://github.com/OpenRSI-Foundation/physics-commons/issues/5501) address the first two crystallization milestones, the latter also covering $u\le0.0101$ in its final remark. See [Barg, He and Wang](https://arxiv.org/abs/2610.11042) for the framework. The series transcription discussed in [#6788](https://github.com/OpenRSI-Foundation/physics-commons/issues/6788) is not used.

**Conditional improvement.** Given the contour construction and certified raw sums specified below, crystallization holds through $u=0.01027$, with single-site disagreement at most $0.01902$. Moreover the ground-state-normalized partition polynomials with the contour boundary convention of #5501 have no zeros for $|u|\le0.01027$. Their log per site in growing squares has an analytic limit in the open disk. No claim is made about arbitrary boundary conditions, the third milestone $0.04$, or the completeness of the phases.

Our main change is to assign a crossing cluster to a defect **inside the component whose phase is being compared**. Thus the ten colors cost one weighted strip, with no first-moment estimate and no sign assumption on the weights. We also count overlaps of the exclusion squares.

## Inputs and notation

Let P denote the [fixed proof of #5501](https://github.com/wwwbxy123/physics-commons-solutions/blob/93f47d4f9be3fe3c959dde73ed2fffa7aa8cd81d/pc-90642/PROOF.md). We assume P §§2–4, the finite combinatorial identity in Lemma 5.2 and the raw estimates of Proposition 7.4 as used in (8.1)–(8.2). In particular the large transfer-matrix computation in P has **not** been independently rerun. These are the precise features needed.

* Ground states $X^q$ are the ten residue classes $x-2\sigma y=r\bmod5$ for $\sigma=\pm1$. They tile the lattice by disjoint five-site crosses. The $q$-contours $\gamma$ have finite defect set $D$, $n=|D|\ge5$, energy $E\in5\mathbb N$, $E\ge n$. Write $B_j=[-j,j]^2\cap\mathbb Z^2$. The connected support is a grid subcomplex consisting of the closed unit-radius squares at $D$ and possibly unit edges between their lattice vertices. Its vertex set is $S=D+B_1$. The filled support $M$ includes all bounded complementary components $W$, each with interior phase $q_W$. Incompatibility means intersecting supports, equivalently overlapping vertex sets.
* Put $z_0=207/512$, $\beta=9/10^5$. The raw sums $\beta_q(x)=\sum_{\gamma:x\in D(\gamma)} z_0^{E(\gamma)}$ over $q$-contours have two values $b_o,b_v$ on occupied and vacant ground sites, with $b_o+4b_v\le5\beta$. Also $\sum_{\gamma:x\in M(\gamma)}z_0^{E(\gamma)}\le951/50000$.
* For a bounded admissible domain $U$, the normalized $\Xi^q(U)$ sums $u^{E(X)/5}$ over the configurations with contour support inside $U$ and exterior $q$. It is the compatible-family partition function with $S(\gamma)\subset U$ and activities
$$
 w_q(\gamma)=u^{E(\gamma)/5}\prod_W \Xi^{q_W}(W)/\Xi^q(W).
$$
This is P Lemma 5.2(1) by gluing, a rational identity valid whenever the denominators are nonzero. All constructions are equivariant under lattice isometries.

## Two geometric estimates

The defects of one contour can be ordered so that each after the first has a predecessor separated by at most $(3,2)$ in absolute coordinates, up to permutation. Indeed the vertices of a connected finite grid subcomplex are nearest-neighbor connected by its edges, and adjacent vertices are within max distance one of their respective defects. Thus two successive square centers on such a path have the stated coordinate bound.

Consequently the overlap of the two radius-$j$ lattice boxes is at least $(2j-2)(2j-1)$ for $j\ge2$. For $j=2$ this overlap contains a $2\times3$ rectangle (possibly rotated), with at least one occupied and at least four vacant sites in every ground phase, as seen by residues modulo five. A full $5\times5$ box has weight $5(b_o+4b_v)$. Subtracting overlaps with predecessors, and using $n\ge5$, gives
$$
 \sum_{x\in D+B_2}\beta_q(x)\le (5+4(n-1))(b_o+4b_v)\le21\beta n .
 \tag{1}
$$
Similarly $|D+B_4|\le(81-42\cdot4/5)n$ and $|D+B_5|\le(121-72\cdot4/5)n$.

Fix an outer contour. Let $\mathcal X$ be a connected cluster of any one phase with union of defect sets $D_{\mathcal X}$ meeting an interior $W$, but with union of vertex sets $S_{\mathcal X}$ not contained in $W$. We claim
$$
 D_{\mathcal X}\cap W\cap(D+B_4)\ne\varnothing . \tag{2}
$$
The cluster support is connected because consecutive incompatible supports intersect. Follow its vertices by nearest-neighbor steps from an interior defect to a vertex outside $W$. The first outside vertex belongs to the outer support: a unit grid edge with interior point in that support would have both endpoints in the support. Thus the preceding inside vertex is at max distance at most two from $D$. If all cluster defects lie inside $W$, a cluster defect within one of that vertex proves (2). Otherwise follow a chain of cluster defects from inside to outside, in steps of max length at most three, using the same grid connectivity argument. The first exiting segment touches the boundary, whose points are at max distance at most $3/2$ from $D$ even on a unit joining edge. The last inside defect is therefore within $3+3/2$ of $D$, which rounds down to four by integrality.

In the union of the strips $W\cap(D+B_4)$ give each lattice site weight $\beta_{q_W}(x)$. Sites occupied in their assigned ground phases have pairwise disjoint five-site crosses. Within one $W$ this is the perfect-code property. For distinct $W$ the lattice distance exceeds two. Indeed adjacent vertices off the support connect along their edge, and diagonally neighboring vertices off the support connect through the open square. For axial distance two a blocking midpoint must belong to $D+B_1$, so one of the two endpoints belongs to that same radius-one square, impossible. This proves disjointness. Write $N_o,N_v$ for the two counts. Since the crosses lie in $D+B_5$,
$$
 b_o N_o+b_v N_v
 \le \beta\max(5N_o,5N_v/4)
 \le \beta\max(|D+B_5|,5|D+B_4|/4)
 \le64\beta n .\tag{3}
$$

## Complex induction

We prove $|w_q(\gamma)|\le |u|^{E/5}\exp[(64+21+24/5)\beta n]$ throughout the stated disk. Then
$$
 |w_q(\gamma)|e^{21\beta n}\le z_0^{E}
$$
because $(207/512)^5(1-(554/5)\beta)^5>0.01027$ and $1-x\le e^{-x}$. Induct simultaneously in all phases on total interior area in open unit squares, as in P Proposition 5.3. At zero area there are no factors to compare. Assume the bound through area $N$.

Use the polymer model truncated at area $N$. By (1) the Kotecký–Preiss criterion with parameter $21\beta n$ holds, since incompatibility requires a defect within max distance two of an outer defect. Apply P Lemma 5.1 with the absolute weights. For the actual complex weights, the absolute series majorizes the log expansion and exponentiating gives the partition polynomial by the formal identity, continued by absolute convergence from a common scaling factor smaller than one. Hence all restricted partition functions of this truncated system are nonzero. The total absolute cluster weight with $x\in D_{\mathcal X}$ is at most $\beta_q(x)$. Here cluster weight includes the Ursell coefficient and its factorial as in P.

For an outer contour of area $N+1$, each interior partition function uses only the truncated system since any contour contained inside takes at least four squares for its support. The denominators are therefore nonzero. Define $f_q(x)$ by distributing each whole-space cluster weight equally over its distinct defect sites. Its two values obey $|f_o-f_v|\le(b_o+b_v)/5\le\beta$, by $|D_{\mathcal X}|\ge5$ and symmetry. For a component $W$ define the error
$$
 B_q(W)=\log\Xi^q(W)-\sum_{x\in W\cap\mathbb Z^2}f_q(x).
$$
Only crossing clusters as in (2) contribute, with weight multiplied by $-|D_{\mathcal X}\cap W|/|D_{\mathcal X}|$. Thus $\sum_W |B_{q_W}(W)|\le64\beta n$ by charging to (2), the pinned cluster bound and (3). For the common phase $q$ every such cluster touches the outer support and hence has a defect in $D+B_2$. Its absolute fractions over disjoint $W$ sum to at most one. Therefore $\sum_W |B_q(W)|\le21\beta n$ by (1).

Finally the discrepancy of the ground-state count in $W$ from $|W\cap\mathbb Z^2|/5$ is at most $|\partial_e W|/5$ by the cross tiling, where $\partial_e$ counts nearest-neighbor edges leaving the lattice set. The total such perimeter over distinct interiors is at most $12n$ since every exiting edge enters a radius-one defect square, of perimeter 12. Hence the total absolute difference of the two bulk sums is at most $(24/5)\beta n$. Combining the three estimates proves the inductive bound. It yields nonvanishing for every finite admissible $U$ by choosing the area cutoff sufficiently large.

For positive real $u$, P Lemma 5.2(2) bounds the probability of an external contour by its weight. The same disagreement estimate and Gibbs limit construction as P §8 now apply with the enlarged range. For the pressure take the full absolutely convergent cluster sums. The two bulk densities are defined as before, bounded in modulus by $b_o/5,b_v/5$ and analytic on the open disk by the uniform absolute majorant. On a growing square the crossing error is subextensive: clusters of diameter at most $L$ charge only a boundary strip of width $L+2$, and the per-site absolute tail of larger clusters tends uniformly to zero by the two site orbits and dominated convergence. First enlarge the square and then let $L$ increase. The normalized log per site, on the branch zero at $u=0$, tends to $(f_o+4f_v)/5$ independently of the phase.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. The standard-library check tests the box overlap inequalities, orbit counts, midpoint obstruction and final rational cutoff. It assumes the raw sums from the cited proof. See [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with derivation, checks and writing. This note has no assigned grade.
