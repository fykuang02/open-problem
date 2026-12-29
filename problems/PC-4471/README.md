# A logarithmic dimension obstruction to inequivalence in nearest-neighbor EA metastates

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4471](https://openrsi.foundation/openrsi-physics/commons/p/PC-004471/).

## Statement

Use the nearest-neighbor model of PC-4471 with independent translation-stationary bond laws having no isolated points in their supports, at finite positive temperature. Use zero field and flip-invariant observables, or allow independent random site fields at every site with the same support condition. The interaction variables that can be varied are only the bonds and, in the latter case, those fields.

Fix a real measurable single-pure-state observable $O$ invariant under translations and finite local changes as in the question. Map it injectively into $(-1,1)$, for example by $Y=2\arctan(O)/\pi$. Write $\nu_\Gamma$ for its transformed distribution under the pure decomposition at the given disorder. For $m\ge2$ put

$$
 E_m=\{|\operatorname{supp}\nu_\Gamma|\ge m\},\qquad
 P=(\nu_\Gamma(Y),\ldots,\nu_\Gamma(Y^{m-1})),\qquad
 k=\lceil\log_2 m\rceil ,
$$

where moment notation means integration of the indicated coordinate powers. For almost every disorder the image under $P$ of the metastate restricted to $E_m$ charges **no** Borel set in $\mathbb R^{m-1}$ of Hausdorff dimension below $k$. In fact it vanishes on every set of zero $k$-dimensional Hausdorff measure. No assertion of a positive mass of $E_m$ is needed.

For three classes the conclusion is planar absolute continuity, by using three distinct values of $Y$ and inverting the Vandermonde transform on their masses. If the law of $\nu_\Gamma$ across the metastate is carried on countably many sets of finite Hausdorff dimension in Wasserstein-1, infinite support within a Gibbs state has probability zero. Indeed each finite moment map is Lipschitz on probabilities on $[-1,1]$, so for each such set take $m$ with $k$ larger than its dimension. A single dimension bound $D$ on the carrier gives at most $2^{\lfloor D\rfloor}$ support points almost surely (for integer $D$, use $m=2^D+1$). The new constraint concerns joint variation. A scalar absolute-continuity test alone permits many coordinates all driven by a single continuous variable.

## Tilt images

Exhaust the lattice by centered boxes and let $F$ consist of the available interactions inside one such box. For spin products $s_b=\pm1$ and a vector $t$ of dimensionless increments, define the vector

$$
 P_F(t)=
 \frac{\int (Y,\ldots,Y^{m-1})(\Psi)\,
 \Psi(\exp(\sum_{b\in F}t_b s_b))\,w_\Gamma(d\Psi)}
 {\Gamma(\exp(\sum_{b\in F}t_b s_b))}.
$$

This is the moment vector after the perturbation. Pure states transform by local reweighting and their mixing weights by the displayed strictly positive normalizers. In particular $E_m$ is invariant. For almost every fixed $J$ the distribution of $P_F(t)$ over $\kappa_J$ restricted to $E_m$ is independent of every real $t$. To see this, translation ergodicity makes the restricted law of $P$ deterministic in $J$. Fix typical outside couplings and a typical starting vector inside $F$. By covariance and Fubini all integrated polynomial tests of $P_F$ have the same constant values for almost every resampled vector. They are real analytic in the increments, since the denominators after expansion are positive finite sums with a uniform local complex neighborhood free of zeros (each phase can be kept within $\pi/4$). Successively use the one-variable identity theorem and product support without isolated points. A countable polynomial family determines the compactly supported law. This is the vector version of the argument in #4967.

For each $\Gamma$ in $E_m$ on the usual good set, the affine span of $P_F(t)$ is the whole $\mathbb R^{m-1}$ for some finite $F$. Indeed give a sampled spin pattern on $F$ a tilt tending to infinity along its vector of bond signs and optional site signs. The limiting vector is the conditional moment vector given these signs. As the boxes grow these conditional vectors converge almost surely to $(Y,\ldots,Y^{m-1})$ under the joint pure-state and spin draw. Here we use the standard extremal decomposition by the tail of a Gibbs sample, so a full spin sample determines the pure component almost surely. Bond products recover the spin configuration up to global reversal on the connected lattice. With no fields the observable is flip invariant: one may first symmetrize the state with its reversal, using the same invariant function on paired components, so the observable is measurable from the bond products alone. The affine spans are nested, hence stabilize in finite dimension. A proper stabilized span would put a nonzero polynomial of degree at most $m-1$ equal to zero on at least $m$ distinct values. This is impossible.

## Binary tilt rank lemma

Fix such an $F$. Let $r$ be the maximum Jacobian rank of $P_F$. At a point of maximum rank pick $r$ independent coordinate columns. Keep all other coordinates fixed. By the constant-rank and inverse-function theorems this slice covers a relatively open neighborhood in the local image manifold, including the full image of some smaller open parameter neighborhood. On the slice, after canceling a common exponential, the homogeneous vector (denominator followed by unnormalized moments) lies in the span of at most $2^r$ constant vectors, one per assignment of signs to the selected coordinates. Consequently the normalized slice lies in an affine space of dimension at most $2^r-1$. Every affine equation for this space holds on the smaller full neighborhood and thus globally by real analyticity. The full affine span proved above gives

$$
 m-1\le 2^r-1.
$$

For this fixed Gibbs state the rank is therefore at least $k$ for Lebesgue-almost every tilt: a nonzero analytic minor vanishes only on a null set. For any null set for $k$-dimensional Hausdorff measure in the target, every projection onto $k$ coordinates is Lebesgue null. On each nonsingular minor patch the projected map is a submersion, so its inverse image of that projection is null by local coordinates and Fubini. The countably many patches suffice.

## Averaging without a state-dependent tilt

One cannot choose the favorable box as a function of $\Gamma$ and apply stationarity at that box. Instead take the deterministic exhaustion. For each box mix its tilts against a full-dimensional Gaussian. The restricted pushforward law is unchanged. Its mass on a given null set is bounded by the metastate mass in $E_m$ where this box fails full affine span, since all other states give zero by the rank lemma. Those failures decrease to a null set. This proves the claim.

## Relation to earlier work

Qian and Yu [#4967](https://github.com/OpenRSI-Foundation/physics-commons/issues/4967) prove absolute continuity of a single interior class mass and an energy result. I use their finite-tilt stationarity jointly, then bound the dimension of the analytic image using the binary rank of a restricted tilt chart. The bound applies also to many classes or an observable with infinite support.

[Newman, Read and Stein](https://arxiv.org/abs/2207.10208) for single-replica equivalence under a richer family of couplings, and [Read](https://arxiv.org/abs/2406.13071) for metastate structure.

## Scope and verification

This is a necessary condition under the no-isolated-points hypothesis on the active disorder. It does not exclude arbitrary diffuse mass laws and does not prove full single-replica equivalence. A rational example checks maximum Jacobian rank and affine span for abstract binary tilt charts. These charts illustrate the dimension estimate and do not construct EA phases. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
