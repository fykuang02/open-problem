# Identical local order and arbitrarily high hyperuniform powers in strictly jammed sphere packings

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1329](https://openrsi.foundation/openrsi-physics/commons/p/PC-001329/). Related threads include [#11165](https://github.com/OpenRSI-Foundation/physics-commons/issues/11165).

Fix a finite observation radius $R$, an entropy deficit $\varepsilon>0$ and an integer $s\ge1$. There exist **two sequences of periodic, saturated, strictly jammed, rattler-free packings** of unit-diameter spheres with identical limiting local patch laws through radius $R$. They both asymptotically minimize the finite-stencil order metric below. One has $S(0+)>0$ while the other has
$$
 c_s|k|^{2s}\le S(k)\le C_s|k|^{2s}
$$
for all sufficiently small nonzero wavevectors of the infinite-volume law. In both cases the limiting entropy per available binary defect site exceeds $1-\varepsilon$ bits. The scale after which these conclusions hold depends on $R,\varepsilon,s$.

The metric measures disorder of defects relative to a prescribed crystalline reference. It does not penalize residual crystalline order. These examples concern metric dependence, leaving the usual amorphous MRJ selection question open.

## Geometric input and metric

Use [Klatt, Acuaviva, Rozas Garcia and Torquato, Theorems 9–10](https://arxiv.org/pdf/2612.32237), including their finite-motion and shear-jamming theorem. In their notation take hcp and the lattice of allowed swap centers with basis $u_1=3a_1,u_2=3a_2,u_3=4h e_3$, $h=\sqrt{2/3}$. Its covolume is $18\sqrt2$. At each site independently of geometric feasibility at other sites one may leave the base motif or replace the three spheres of the adjacent triangle with a single sphere at its center. The minimal site separation is 3, above the strict cutoff 2 of that theorem. Thus **every** periodic choice is strictly jammed in every cell including against finite motions, and has no mobile particles. There is no numerical rigidity tolerance in this reduction. I take that geometric theorem as given.

Use signs $Y=\pm1$ with $+1$ denoting a swap. Let $D$ be the finite stencil of sites within $2R+4$ of one site, including the center, expressed in lattice coordinates. A concrete order index is
$$
 1-H_2(\text{empirical sign patterns on }D)/|D|.
$$
Use base-two Shannon entropy, sampling centers uniformly on a period. Take the infimum over congruent descriptions by the above motif family and assign 1 when there is no such description. This defines a rigid-motion invariant nonnegative index on periodic packings. It favors a fully mixed local defect field. The iid fair law attains zero in the limit. The second law below also has iid fair restrictions to $D$, so the same holds for it. Moreover any physical ball of radius $R$ depends, given the lattice shift, only on signs of sites of diameter at most $2R+2$, since the removed spheres are within one unit of their swap sites. Hence any bounded statistic of such patches under uniform translation has the same limit. Particle-centered patch statistics also agree by counting centers in one underlying cell and averaging their patches, using the stencil around any site affecting each such patch.

## Independent blocks on widely spaced sublattices

Choose an integer $H$ divisible by three so large that the shortest nonzero vector in the $H$-fold dilated lattice exceeds the diameter of $D$. In each residue class modulo $H$ use lines with consecutive spacing $Hu_i$. Assign equal numbers of residue classes to each direction $i=1,2,3$. Partition each line into consecutive blocks of $B=2^s M$ entries. All partitions can be chosen periodic with a common period $HB$ in lattice coordinates. Randomize the global origin uniformly over that period cell.

For large odd $M$ choose a largest class $\mathcal A$ of strings $v\in\{-1,1\}^M$ sharing all moments
$$
 \sum_{\ell=0}^{M-1} v_\ell\ell^r,\qquad 0\le r\le s .
$$
There are at most $\prod_{r=0}^s(2M^{r+1}+1)$ moment lists. Consequently $\log_2|\mathcal A|/M>1-\varepsilon$ for sufficiently large $M$. The common zeroth moment $b$ is nonzero by parity.

Within each block concatenate $2^s$ independent uniform strings from $\mathcal A$, multiplying string $j$ by $\tau_j=(-1)^{\operatorname{popcount}(j)}$ for $0\le j<2^s$. Multiply the block by one further independent fair sign $\xi$. Different blocks are independent. Every sign is marginally fair, and every site on a translated stencil belongs to a distinct residue class. Conditioning on $\xi$ shows the block entropy per site is at least $\log_2|\mathcal A|/M$. Global randomization of the discrete phase does not decrease this entropy rate.

For a resulting block $y$, its moments vanish through order $s-1$, and
$$
 \sum_{\ell=0}^{B-1} y_\ell \ell^s
 =\xi b M^s (-1)^s s!2^{s(s-1)/2}.
$$
Expand the shifted powers by the binomial formula and use $\sum_j\tau_j z^j=\prod_{r=0}^{s-1}(1-z^{2^r})$ at $z=e^t$ near $t=0$. This ensures the leading nonzero power, including in the presence of large within-block entropy.

## Diffraction and windows

Let $\nu=1/(18\sqrt2)$, $\rho=\sqrt2-\nu$ and $F(k)=1-\sum_{a=1}^3 e^{-ik\cdot t_a}$ with $t_a$ the removed offsets. The conditional mean packing measure, given the lattice phase, is periodic with the same motif averaged at every site. It gives only Bragg peaks separated from zero after removing the forward beam. On a punctured neighborhood of zero the other part of the center structure factor is exactly
$$
 S(k)=\frac{\nu|F(k)|^2}{4\rho}
 \frac{1}{3B}\sum_{i=1}^{3}
 \mathbb E\left|\sum_{\ell=0}^{B-1}y_\ell e^{-i\ell H k\cdot u_i}\right|^2.
$$
Indeed the random part is the translated swap motif times $Y/2$. Cross-block covariances vanish and a fraction $1/3$ of the sites lie in blocks of each orientation. Since $F(0)=-2$, the first nonzero block moment gives the claimed bounds. The continuous function $\sum_i|\omega\cdot u_i|^{2s}$ is strictly positive on the unit sphere. For iid signs the entire block average is 1, recovering $S(0+)=\nu/\rho$ from the cited independent-swap construction.

For a ball of radius $L$, only blocks within a bounded thickness of its boundary contribute conditional count variance in the balanced construction. A fully included block has a deterministic swap count. There are $O_{H,B}(L^2)$ boundary blocks with bounded individual variance. The conditional mean contributes $O(L^2)$ as well by shift averaging the periodic mean measure. Indeed its Fourier coefficients are bounded and the ball transform at nonzero reciprocal $G$ is $O(L/|G|^2)$ for $L\ge1$, with $\sum_{G\ne0}|G|^{-4}<\infty$. For iid signs fully included sites instead contribute $\nu |B_L|+O(L^2)$ variance.

## Periodization and what a finite sample sees

Take tori of side $nHB$ in lattice coordinates, keeping complete blocks, then repeat. A fixed finite pattern frequency is an average of bounded variables with a bounded number of dependent neighbors because $H,B$ are fixed. Its variance is $O((nHB)^{-3})$, with a pattern-dependent constant, about the infinite law averaged over the finite phases. Thus almost surely all fixed cylinder frequencies converge simultaneously by Chebyshev and summability. This also yields deterministic sequences and convergence of the autocorrelation against fixed compactly supported tests, by finite motif expansion. The diffuse formula is for the resulting infinite-volume correlation, **before** sending $k$ to zero. Any one periodic sample has discrete diffraction. Resolving the asymptotic powers requires $B H \max_i|k\cdot u_i|\ll1$ as well as sufficiently many periods of the block geometry in the torus.

Relative to [#11165](https://github.com/xiaohuang-6/pc-1329-mrj-hyperuniformity-bounds/blob/f47c80270dc6c62c648f2eef8a468ea761b5be61/proof.md) the issue here is degeneracy under a local order index in three dimensions. The iid branch and rigidity are prior work of Klatt et al. The moment-coded high-entropy branch and matching of all prescribed finite-radius patch laws give the separation.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later, standard library only. See the [script](check.py), [saved output](check_output.txt) and [research summary](log.md).
