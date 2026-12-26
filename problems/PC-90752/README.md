# PC-90752 · From localization of integer heights to strict colour bias

**Proposed proof of the [box statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090752/), using the localization result of Bo Chen.** For the specified zero-temperature measure in dimension three,
$$
 \lim_{n\to\infty}\mathbb P_n(f(0)=0)>1/3.
$$
The proof uses the uniform variance theorem in [PC-1545, submission 2797](https://github.com/OpenRSI-Foundation/physics-commons/issues/2797), [Chen's proof at a fixed revision](https://github.com/bochencs/pc1545-homomorphism-height-localization-d3/blob/d4bd32ccc873002b9490752fd2deee4012014c5f/PROOF.md). This is an AI-checked Commons result. It should receive independent mathematical review. The implication from localization is proved here. No quantitative value of the limiting bias, positive-temperature extension or periodic-boundary claim is made.

[The proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5785) correctly notes that a symmetric log-concave one-site height law alone could have equal colour probabilities. We use two additional properties. A vanishing one-site bias would give **joint** colour symmetry. The spatial mean of the squared height, on the other hand, determines the additive constant of a lift up to at most two choices. Three cyclic shifts cannot fit.

## Boundary conditions and the input

Use the convention $f=h\bmod 3$ with height parity equal to site parity. Along an oriented edge use the unique increment in $\{-1,1\}$ matching the colour difference modulo three. Its circulation around a unit square is even, at most four in magnitude and divisible by three, hence zero. Unit squares generate the cycles of the box, so integration from a pinned even vertex gives a unique lift. Along the connected boundary graph, consecutive even vertices two steps apart have equal heights, since the difference is in $\{-2,0,2\}$ and is divisible by three. Thus all even boundary heights are zero and all odd boundary heights are $\pm1$.

Add every exterior neighbour of an odd boundary vertex to the box, obtaining $D_n$. All new sites are even and are assigned height zero. This extension is unique and compatible with every lift. The internal boundary of $D_n$ consists of the original even boundary and the added sites. Original even boundary sites retain exterior odd neighbours, and each new site has an exterior neighbour further out. Conversely every admissible height on $D_n$ reduces to a colouring in the question. Thus the uniform laws correspond exactly.

The localization input is a uniform second moment bound for the height at each site on finite domains with even internal boundary pinned to zero. In fact we only need tightness on even-radius $\ell^1$ balls and a finite second moment in the limit. By [Chandgotia, Peled, Sheffield and Tassy, Theorem 1.1, the remarks on p. 5 and Lemma 2.2](https://arxiv.org/pdf/1810.10124#page=4), the height laws converge locally to an even-translation-invariant law $\nu$. In their external boundary convention take as free set the original cube minus its even boundary. These free sets increase to the full lattice and have even external boundary. The limit agrees with that for balls. The second moment is finite by truncation and Chen's bound. Denote the limit colour law by $\pi$. We do **not** assume ergodicity of the signed heights.

## Concentration of the spatial mean square

We detail the extension of the pinning argument of Chen, Sections 1–2, to unbounded heights. Write $a=|h|$. On any finite pinned domain the mass of an admissible $a$ is proportional to $2^{k(a)}$, where $k$ counts positive components, because each has one independent sign. The mass is log-supermodular. Indeed minima and maxima preserve admissibility by parity and the Lipschitz property. All odd sites are positive. A positive even site identifies its neighbouring odd sites in a connectivity class. Consequently $k$ is the number of odd vertices minus the rank of the differences of their basis vectors within those identifications. The rank is submodular in the set of positive even sites, by the dimension formula for sums and intersections of subspaces. These facts prove the lattice condition. It continues to hold after imposing any upper bound on a single absolute height, as this constraint is closed under minima and maxima. The finite FKG inequality therefore applies also under such a bound.

Fix a positive integer $M$ and $F_x=\min(a(x)^2,M)$. For a fixed smaller even-radius ball $D$ around zero in a larger ball $D'$, and $y$ outside $D$, condition on $F_y<j$, $1\le j\le M$. Whenever feasible, pinning the internal boundary of $D$ to zero is still possible under this condition, as the configuration zero on even and one on odd sites shows. The pinning event is decreasing, so conditional FKG yields
$$
 \mathbb E_{D'}[F_0\mid F_y<j]\ge\mathbb E_D F_0.
$$
The right side follows from the separation by the pins, summing the signed configurations. Multiply by the conditioning probability and sum over $j$. Since $\sum_j\mathbf1_{\{F_y<j\}}=M-F_y$, ordinary FKG and this inequality imply
$$
 0\le\operatorname{Cov}_{D'}(F_0,F_y)
 \le (M-\mathbb E_{D'} F_y)(\mathbb E_{D'}F_0-\mathbb E_D F_0).
$$
First send $D'$ to infinity. Increasing $D$ then shows covariance decay at arbitrary large separation for fixed $M$.

Let $B_R$ denote the even sites in the radius-$R$ cube. Even-translation invariance and the covariance bound imply $|B_R|^{-1}\sum_{x\in B_R}F_x\to\mathbb E_\nu F_0$ in $L^2$ by counting near pairs and bounding the remaining covariances uniformly. Removing the truncation costs at most $\mathbb E_\nu[h(0)^2-F_0]$ in $L^1$, uniformly in $R$. Hence
$$
 |B_R|^{-1}\sum_{x\in B_R}h(x)^2\longrightarrow m_2=\mathbb E_\nu h(0)^2
 \quad\text{in }L^1. \tag{1}
$$

## From one unbiased site to joint symmetry

In the finite box mark all vertices reachable from an even boundary vertex by a path using only colours 0 and 1. An even marked vertex is necessarily 0 and an odd marked vertex is 1. Interchanging 0 and 1 on **all unmarked components** of these two colours gives a measure-preserving involution. It respects every boundary condition because the even pins are marked and every odd boundary vertex is adjacent to one. Thus at every even $x$,
$$
 \mathbb P_n(x\text{ marked})=\mathbb P_n(f(x)=0)-\mathbb P_n(f(x)=1).
$$
With symmetry between 1 and 2 this proves that the limit at the origin is at least $1/3$.

Suppose equality holds. Even-translation invariance of $\pi$ makes the marking probability tend to zero at every fixed even vertex. A marked odd vertex has a marked even neighbour, giving the same conclusion at odd vertices. By a union bound the involution therefore acts as the full transposition on any fixed window with probability tending to one. Hence $\pi$ is invariant under $(0\,1)$ and already under $(1\,2)$. In particular it is invariant under adding one modulo three everywhere.

## The obstruction to a cyclic shift

Take a deterministic subsequence of $R$ along which (1) holds almost surely. Sample $f$ from $\pi$ and consider $f,f+1,f+2$ modulo three. By the supposed symmetry all three have law $\pi$. For each, sample a height lift by the regular conditional distribution of $\nu$ given its colours. Almost surely all three lifts have mean square tending to $m_2$ along the same subsequence. Their gradients agree since colour differences determine increments, so they are $h,h+b,h+c$ for distinct nonzero integers $b,c$ (different residues modulo three). Subtracting the mean squares for the first two shows
$$
 \frac{1}{|B_R|}\sum_{x\in B_R}h(x)\longrightarrow -b/2.
$$
The third lift forces the same averages to tend to $-c/2$, a contradiction. This proves strictness.

## Consequence for extremal states

There are at least six distinct extremal Gibbs measures for proper three-colourings, each ergodic under even translations and with a nonzero staggered colour bias. This also addresses part of Beyond (b). We make no assertion of exhaustiveness or of full symmetry between the two remaining colours in each extremal state.

At odd vertices the same involution gives marking probability equal to $\mathbb P_n(f=1)-\mathbb P_n(f=0)$. Whenever the origin is marked in a large cube, some adjacent odd vertex is marked. By the union bound and even-translation invariance in the limit, the limiting odd marking probability is at least one sixth the strictly positive even one. Hence in $\pi$ the probability of colour zero is strictly below $1/3$ at odd sites.

Decompose the height Gibbs law $\nu$ into ergodic components for the full-rank sublattice of even translations. Almost every component is an even-translation ergodic height Gibbs measure, hence extremal by [Chandgotia et al., Theorem 1.3 and the decomposition argument preceding Eq. (10)](https://arxiv.org/pdf/1810.10124#page=4). Its projection modulo three is a colouring Gibbs measure. Given outside heights for a cube, every compatible proper filling of the colours has a unique compatible height filling. Indeed square integration works on the full lattice and the exterior of the cube is connected, so fixing one exterior height fixes them all. The resulting uniform conditional colouring law depends only on outside colours, and cube specifications suffice by consistency. The projection inherits even-translation ergodicity and tail triviality since the inverse image of a colour tail event is a height tail event. Thus it is extremal among colouring Gibbs measures.

For a projected component let $v_i=\mathbb P(f(0)=i)-\mathbb P(f(e_1)=i)$. The average of $v_0$ over the decomposition is strictly positive by the two sublattice inequalities in $\pi$. Choose a component as above with $v_0>0$. Its vector satisfies $\sum_i v_i=0$. Cyclic colour shifts and a unit translation give the three cyclic permutations of $v$ and their negatives. These six vectors are distinct, since a nonzero zero-sum vector cannot be fixed by a three-cycle, and no power of a three-cycle can send it to its negative. This distinguishes the six states.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` using the standard library. It exhausts the first three-dimensional cube and two planar controls, checking the lift and the contact identity at every vertex. The strict infinite-volume statement relies on localization, so the planar checks give no such conclusion.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
