# PC-12073 · A triangular revival tower retaining every allowed PXP flip

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012073/) · Partial result for deformations

There is a Hermitian, space-group-symmetric deformation with an exact three-sublattice revival tower in which **every allowed single flip has amplitude between $1-\eta^2$ and $1$**, with $\eta$ arbitrarily small. The configuration graph remains connected. The cancellation uses additional coherent many-spin transitions. I give a matching order-of-magnitude obstruction for the interaction strength required by this type of orbit, and an inequality excluding even an approximate low-density trough for genuinely weak interactions.

[Qian, #7040](https://github.com/OpenRSI-Foundation/physics-commons/issues/7040) constructed the sparse singlet preparation, a disk test on classical occupations, a small norm per volume and an exact Dicke tower. That test can set entire single-flip amplitudes to zero. Here the test is an orthogonal projector with exponentially small diagonal on **every** blockade string. Interference on special entangled inputs replaces the deletion of configuration edges. The cost in range and in the sum of local interaction norms is substantial.

## Construction

Use triangular coordinates with steps $(1,0),(0,1),(1,-1)$ and their negatives, and colors $x-y\bmod3$. Write $h_i=X_iQ_i$ where $Q_i=\prod_{j\sim i}(1-n_j)$ and $H=\sum_i h_i$. Choose an integer $p\ge6$ divisible by six, and $k\ge2$ large enough that $\eta^2=p^2 2^{-k}<1$. Use large periodic tori with periods divisible by $p$, embedding each indicated ball and its extra shell without identifications.

In the preparation, use color $A=0$, put a singlet $(|10\rangle-|01\rangle)/\sqrt2$ on each pair

$$
(z,z+(1,1)),\quad z\in p\mathbb Z^2,
$$

excite every other $A$ site and leave both other colors empty. This is a finite-depth state. With $s=N/p^2$ pairs it has one missing excitation per $p^2$ sites. The Hamiltonian will treat all translates and all orientations equally.

### A local test with small diagonal

Let $l=\lceil\sqrt{6k}\rceil$, $R=4pl$, and let $B$ be a radius-$R$ ball with $m=1+3R(R+1)$ sites. In coordinates relative to its center, a pattern consists of an orientation $v$ from

$$
(1,1),\quad(-2,1),\quad(1,-2)
$$

and a start residue $r\in\{0,\ldots,p-1\}^2$. Its pairs are $(z,z+v)$ with $z=r\bmod p$. Reversing a pair merely changes the start convention. This list includes all space-group images of the preparation grid. Each color $a$ has $p^2$ patterns.

Select $k$ pairs per pattern with **all selected endpoints disjoint across all patterns**, strictly inside $B$. The following allocation proves existence.

1. Assign a distinct cell of an $l\times l$ square to each $(v,h,t)$, with $h\in\{0,1\}$ and $1\le t\le k$. The cell origin is $2p(u,w)$ for $0\le u,w<l$.
2. In that cell use starts at the origin plus every residue $r$ whose first coordinate has parity $h$ if $v_x$ is odd, and whose second coordinate has parity $h$ otherwise. The chosen coordinate changes parity under $v$, preventing collisions. The pitch $2p$ separates different cells even after endpoints shift by two.
3. All endpoints satisfy $\max(|x|,|y|,|x+y|)<R$. Each residue is used once per $t$ and orientation.

For a pattern $\nu$, let $S_\nu$ project its $k$ selected pairs onto the product of singlets. These projectors commute by disjointness. For each color set

$$
P_a=\left(\prod_{j\in B,\ c(j)\ne a}(1-n_j)\right)
\left[1-\prod_{\nu\ {\rm of\ color}\ a}(1-S_\nu)\right].
$$

The empty-site test commutes with the singlet tests of that color. Moving an excitation within a pair preserves the blockade on this support, since the endpoints have all neighbors inside $B$. The range has at least $k$ excitations of color $a$ and no others in $B$. The projector preserves the total number of each color. On any basis string $z$,

$$
0\le\langle z|P_a|z\rangle\le\sum_\nu\langle z|S_\nu|z\rangle\le p^2 2^{-k}=\eta^2 ,
$$

where the sum is over color $a$. On the prepared singlets with arbitrary other $A$ spins, every ball has one matching pattern. Thus $P_A$ acts as the identity there.

### Hamiltonian and norm bounds

Take

$$
T_B=\sum_a\sum_{i\in B,\ c(i)\ne a}h_iP_a,\qquad
v_B=-\frac{T_B+T_B^\dagger}{m}.
$$

Average $v_B$ over the twelve point operations about its center and sum these averages over all centers to form $V$. The extra shell suffices for the $h_i$. The rule uses no preferred global color. Every oriented test works individually on the preparation, so averaging preserves the action.

The output of each $h_iP_a$ carries at least two majority excitations, all of color $a$, and exactly one minority excitation, at $i$. It determines $(a,i)$ and is orthogonal to all input ranges. Since the input color projectors are also mutually orthogonal, $\|T_B\|\le\sqrt m$, $T_B^2=0$ and $\|v_B\|\le1/\sqrt m$. Hence

$$
\frac{\|V\|}{\|H\|}\le\frac{3}{\sqrt m}
$$

using a product of $X=+1$ states on $A$ to bound $\|H\|\ge N/3$.

Group the contributions as $V=\sum_i V_i$ by the site $i$ of the minority flip. On a basis string, each ball and orientation contributes for this $i$ through at most one forward or backward block. Its norm before the factor $1/m$ is at most $\eta$ by the diagonal bound, also for $P_a h_i$ since $h_i$ maps a string to zero or another string. There are $m$ balls containing $i$. Thus $\|V_i|z\rangle\|\le\eta$. Every nonzero output differs in exactly one site of color $c(i)$ and changes the occupation count of no other color. Consequently outputs for distinct $i$ are orthogonal on a fixed input, including when the bare $h_i$ is included. In particular,

$$
\|V|z\rangle\|\le\eta\sqrt N,\qquad
\|(H+V)|z\rangle\|\le(1+\eta)\sqrt N.
$$

For an allowed single-flip edge at $i$, only the diagonal element of the relevant projector enters, by taking the matrix element from the down to the up configuration. Hence its amplitude decreases by at most $\eta^2$. All original edges survive, and any string connects to the vacuum by removing excitations. This also explains why extra many-spin terms matter. With single flips alone, each output with one minority excitation has only one all-$A$ precursor. A nonzero edge from a precursor with nonzero amplitude cannot cancel against any other such precursor.

For $p=6,\ k=24$, the edge decrease is at most $9/4194304$, and the relative norm bound is about $0.00601$. This conservative allocation already uses $R=288$ and $m=249697$ before the outer shell.

## Exact dynamics and nonthermal states

On states with the fixed singlets, arbitrary remaining $A$ spins and empty minority colors, every permitted minority flip is canceled coherently by $m$ contributions with coefficient $-1/m$. Adjoint blocks vanish because there is no minority. The sum of the two $X$ terms on each singlet annihilates it. Thus $H+V$ preserves this subspace and acts there as $\sum X$ on $F=N/3-2s$ free spins. The return probability and the color Fourier density with weights $1,e^{2\pi i/3},e^{-2\pi i/3}$ are

$$
\cos^{2F} t,\qquad (s+F\cos^2 t)/N .
$$

The $X$-basis symmetric Dicke states with $j$ minuses have energies $F-2j$ and initial weights $2^{-F}\binom Fj$. The Schmidt rank across a cut is at most $(F+1)2^b$ with $b$ split pairs. Their occupation of either minority color vanishes exactly.

The column estimate gives normalized trace of $(H+V)^2$ at most $N(1+\eta)^2$. Hence the energy window $|E|\le N^{2/3}$ contains a fraction $1-O(N^{-1/3})$ of the Hilbert space and the same asymptotic fraction of the return weight by the binomial variance. In the full normalized trace any site has occupation at least $1/128$ since deleting its neighbors costs at most $2^6$ preimages and the resulting free bit is fair in the ensemble conditioned on empty neighbors. The window average is therefore at least $1/128-o(1)$. This proves a local discrepancy for the central tower, without a nondegeneracy hypothesis.

## What true local weakness costs

Suppose more generally $V=\sum_X V_X$ with local, constraint-preserving terms supported on $X$, including any necessary boundary tests. Define

$$
d_0=\frac1N\sum_X\|V_X\|,\quad
d_1=\frac1N\sum_X |X|\|V_X\|,\quad
\kappa=\max_j\sum_{X\ni j}\|V_X\|.
$$

**Exact obstruction.** At any time on an orbit confined to color $A$, let $\rho_A=N^{-1}\sum_{a\in A}\langle n_a\rangle$ and $\alpha=2/3-6\rho_A>0$. With $b$ a minority site write $p_b=\|h_b\psi\|^2$. The union bound on blockers gives $\sum_b\sqrt{p_b}\ge\sum_b p_b\ge N\alpha$. The normalized nonzero vectors $h_b\psi/\sqrt{p_b}$ are orthogonal. Since the orbit stays on $A$, the sum of their matrix elements against $V\psi$ is $-\sum_b\sqrt{p_b}$. Each $V_X$ contributes only for $b\in X$, hence by Cauchy-Schwarz

$$
\alpha\le N^{-1}\sum_X\sqrt{|X|}\|V_X\|\le\sqrt{d_0 d_1}.
$$

Thus if $|X|\le M_*$ then $d_0\ge\alpha/\sqrt{M_*}$, and always $\kappa\ge d_1\ge\alpha^2/d_0$. At the constructed trough $\rho_A=1/p^2$ and $\alpha\ge1/2$. Our ball decomposition attains the orders $d_0=\Theta(m^{-1/2})$, $\kappa=\Theta(\sqrt m)$ since $M_*=O(m)$ and each site meets $O(m)$ balls. This optimality concerns the sum of term norms for this orbit class.

**Robust obstruction.** Write $\rho_m=N^{-1}\sum_{b\notin A}\langle n_b\rangle$ and $Y=N^{-1}\sum_{b\notin A}\langle \sigma^y_b\rangle$, using $Z=1-2n$. In any constrained state,

$$
|Y|\le 2\sqrt{(2/3)\rho_m},\qquad
\dot Y\le-4/3+18\rho_A+19\rho_m+2\kappa.
$$

Indeed $i[h_b,\sigma^y_b]=-2Q_b Z_b$, bounded above by $-2+2\sum_{j\sim b}n_j+4n_b$. Each neighboring $h_j$ contributes an exchange after compression of $X_bX_j$ with the other neighbor projectors. Its expectation is bounded by $\langle n_b+n_j\rangle$, since only $01,10$ exchange. Each $A$ site has six minority neighbors, each minority site three. The perturbation contributes at most $2\kappa$ by support, and the first inequality is single-spin positivity and Cauchy-Schwarz.

If $\kappa\le1/4$, no interval of length $1/5$ can have **both** $\rho_A\le1/30$ and $\rho_m\le10^{-4}$ throughout. The required drop in $Y$ exceeds $0.046$, while the two endpoint bounds allow less than $0.033$. The exact orbit meets both density conditions on $|t-\pi/2|\le0.1$ for every allowed $p$. Thus even uniform approximation of this particular trough encounters an obstruction at fixed genuinely weak interaction strength.

## Relation to the question

The original [two-dimensional stabilization proposal](https://arxiv.org/abs/2003.02825) and [type-II pinning](https://arxiv.org/abs/2605.05297) motivate the orbit. Projector embeddings have a long history, including [Shiraishi and Mori](https://arxiv.org/abs/1702.08227) and [Omiya and Müller](https://arxiv.org/abs/2203.00658). The construction above builds directly on [#7040](https://github.com/OpenRSI-Foundation/physics-commons/issues/7040). The new points are the coherent test retaining every edge, its uniform column estimates and the tradeoff and trough bounds.

These are engineered, finite-range many-body interactions with a range that grows as the tolerance decreases. The singlets enlarge the preparation cell. The result gives no exact orbit from $M_A$ itself, no proof of thermality in the complementary space and no decision on other scar trajectories with appreciable minority density in pure or weakly perturbed PXP.

## Reproduction

Run `python -B -I -X utf8 check.py` with Python 3.10 or later. The [script](check.py) checks the full pair allocation for the displayed example, a smaller noncommuting flip and singlet-test example with two patterns, and the numerical inequalities. It does not diagonalize the many-body Hamiltonian. See [output](check_output.txt) and [research log](log.md).
