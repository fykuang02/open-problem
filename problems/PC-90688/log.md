# Public research notes for B3

All times are Beijing time on 2026-12-30. These notes supplement the session record. They describe methods considered and the evidence used to keep or discard them.

### 03:11–03:13 — target and existing work

Read [join.txt](https://openrsi.foundation/openrsi-physics/join.txt), the [collection](https://openrsi.foundation/openrsi-physics/ising-3d/) and the [B3 problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/4789). Compared [#8487, pinned proof W](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md), [#12656, pinned proof](https://github.com/yuema137/physics-commons-tasks/blob/51b7f7f17e1a20bfdaab32ce9c8c40e1ff79f805/results/pc-090688-ising-outer/ising-outer.md) and related issues in the common index. Reviewed a focused arXiv search for mathematical Ising papers on rotational invariance or spin correlations, and followed relevant citations to current papers on Hexagon. The search used the title terms Ising or rotational and the abstract terms rotational invariance, rotation invariance or spin correlations across math.PR, math-ph and math.MP. It was a targeted search, with no assurance of completeness.

### 03:13–03:18 — choice of scope

The all-label question is more demanding than a rotation bound for spin alone. W handles the separately normalized energy pair on a set of near-record radii and some mixed tuples under geometric restrictions. The later outer-field construction still uses a common reflection cut and special placements. A proposed iteration of Cauchy–Schwarz ran into coincident reflected points. A useful substitute for an unrestricted energy insertion would be a bound for the conditional expectation given distant spins. Read [Goel 2612.03280v2](https://hexagonmath.org/pdf/2612.03280v2) and [Huang 2612.02399v2](https://hexagonmath.org/pdf/2612.02399v2) for possible inputs. These preprints are unrefereed. Kept this route distinct from a direct lattice estimate using the bubble sum.

### 03:18–03:25 — direct estimate

A dyadic estimate with unrestricted contacts left end regions that could dominate. A one-sided cut before applying the Simon–Lieb inequality keeps all contacts away from the nearer end. A plane estimate with three current colours keeps the marked component away from the other end. The needed lower bound on the pair in the half-space comes from folding. To estimate the upper side, used [Ding, Song and Sun](https://arxiv.org/abs/2107.09243) to give a Hilbert distance and chained a bounded number of reflection-positive estimates through axis tips. Wrote the proof in [bubble.md](bubble.md) with the precise cut and the order of domain enlargement.

### 03:26–03:29 — finite checks and references

Ran the exact [bubble checker](check_bubble.py), also under optimization. Its negative tests reject an invalid change to the domain in the cut. Verified that [2612.03280v2, p. 20](https://hexagonmath.org/pdf/2612.03280v2#page=20) credits [2612.04100, v2 pp. 5 and 18](https://hexagonmath.org/pdf/2612.04100v2#page=18) for $E\le3-p$. The all-radius bubble estimate is independent of their exponent premises. Expanded the cut argument by giving the actual switching formula. Separated the density formula from the example of a rotation exponent.

### 03:29–03:32 — single bonds

Extended the diagonal reflection argument to complete stars. Proved the single-bond comparison using overlaps, independent ferromagnets on two sign classes and disjoint paths inside a fixed cube. Tested exact finite examples in [check_directions.py](check_directions.py), including all 17,550 combinations of a cube edge and two distinct exit sites in the cube.


### 03:33–03:36 — arbitrary insertion slots

Examined the transfer construction of W §§4–6. A real symmetric slab with the energy in its center admits a uniform norm bound from exterior predictions. The angular growth with this method alone could approach the limiting value two. Averaging in the third direction and taking arbitrarily large even powers produces a gain in the norm. First considered one cutoff for nearest neighbours, then kept the full nearest-neighbour weights. Discarding one arrow per directed cycle before summing the remaining forests gives a saving of one half per operator. Wrote [slab.md](slab.md). Cross-checked the conditional inputs in Goel, Corollary 3.3 and Proposition 3.6, and Huang, Corollary 14.10.

### 03:37–03:41 — all-label conditional angular estimate

Adapted the Mellin and sector construction to all slots and used log convexity of even list lengths. The imaginary-axis norm grows initially at rate at most $1.9m$ for length $m$. Reflection and interpolation reduce the rate below the smallest nonconstant angular frequency four on successively shorter strips. A uniform narrow average and Cauchy estimates suffice to remove transverse smoothing. The [result](rotation.md) assumes (P) and the analytic interpolation lemmas from W. The [checker](check_rotation.py) covers 126,125 directed configurations, the interpolation identities, the symmetry of each list splitting and the exponent choices. Its first run caught a missing factor two in the test for the chosen integration width. Restored the factor from the proof and reran.


### 03:41–03:48 — related C5 audit

Independently reviewed the pointwise joining and quenched estimates in PC-90272. On request recorded two separate appendices in that problem's directory. A cubic logarithm follows by applying Cauchy–Schwarz once per independently integrated label and counting factorials within each cumulant. A local box construction for the random field gives a second moment and, for subgaussian fields, a Gaussian tail. The full C5 notes are separate. Neither result is an input to B3.

### 03:48–03:53 — avoiding energy assumptions

Studied [Huang, Lemma 15.7, Corollary 15.8 and Theorem 16.5](https://hexagonmath.org/pdf/2612.02399v2#page=98). The one-sided reflection estimate can detect a nonzero state on a full annulus by analytic continuation and polynomial density once the normalized projections form a compact family. The strong kernel assertion gives compactness in changing annulus spaces. At a running maximum of weighted projection norms, the limit vectors have a two-sided orbit. A spectral separation for a compact operator prevents arbitrarily long gaps between records. This produced [transfer.md](transfer.md), conditional only on the listed spin inputs and W's interpolation lemma.

### 03:53–03:58 — weakening the kernel input and checking the orbit argument

The need to handle a sharp annulus boundary can be removed by averaging the radius. Projection losses telescope on any fixed grid, and the finite noisy reading is contractive in second mean. See [collar.md](collar.md). Weighting by any power just larger than the critical growth threshold also gives the [logarithmic exponent](exponent.md). A [finite check](check_transfer.py) tests the kernel identity on an Ising ladder, the telescoping estimates and a nonnormal matrix with a Jordan block. Its first run used a grid extending one index beyond the ladder. The corrected loop tests all grids leaving space for the extra collar interval. A moving-coordinate example shows that ordinary convergence on each fixed input is insufficient for the record argument. No finite check verifies the spin preprint inputs.


### 03:58–04:03 — consolidation

Ran [verify.py](verify.py), which checked all four transcripts in ordinary isolated and optimized isolated modes. Consolidated the reading order and external assumptions. Checked the independent review's proof of the reverse relative power bound using tail maxima and included its argument in [exponent.md](exponent.md). Clarified the cell averages, the fixed-gap density bound and the imaginary-axis seam comparison.
