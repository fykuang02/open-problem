# Checks of the four partial results

29 December 2026. The review used separate AI passes on the one-plane proof, contrast and width comparison, and two current arguments. These are internal checks. No expert review or computer-verified infinite-volume proof is claimed.

## 1. Axial bounds and their width consequence

* [Slabs](slabs.md) uses a free box symmetric about just one site plane. A path ending on the plane toggles two marks in the unfolded graph. The conditional current on the complement of the exposed component has no sources, even when the two lower marks coincide. The finite cut must work for disconnected sets with holes. For the limit first hold the cut radius fixed, exhaust the symmetric box, then use subcritical summability.
* In (10) the three length powers are taken along the **same** subsequence. The revised proof only needs a small inner rectangle, for which we give a direct argument. Comparing each direction along a separately maximizing sequence would not prove the joint constraint. The full profile remains useful in the bounds at a specified radius. For (17) we checked the repeated-scale sum and the truncated last shell. The upper index can repeat at most twice for each selected direction.
* In [Widths](widths.md) one has to use the smaller of the row mass and the integrated axial count before integrating over levels. The convolution factor in the width is $M/(M^2+s^2)$, while for the log-level density it is $s/(M^2+s^2)$. The signed difference has the order $m_B-m_A$ when comparing $\log(W_A/W_B)$. The conclusion at the count threshold is conditional. No realization of $D=2$ or universal upper bound $P_{\rm ax}\le2$ has been demonstrated.

## 2. Splitting a pair of equal couplings

* [Contrast](contrast.md) uses the two coordinate and two diagonal mirrors in the equal-coupling plane. Applying either diagonal estimate to a vertical Fourier slice is justified by finite wave packets and subcritical summability. Even diagonal harmonics have controlled mass by positivity at zero and at $\pi$. The odd ones are bounded by adjacent even terms, except for the first. Averaging twice is valid on the torus even though the diagonal change of coordinates has determinant of magnitude two.
* The vertical transfer measure between different sites can have either sign. Positivity is used for the operator and the spectral support, with total variation bounded by Cauchy–Schwarz. The sign partition belongs to the approximating polynomial. Sign changes of the original sequence need no separate bound. The covariance tail is uniform up to criticality. The pressure derivative interpretation only uses strictly subcritical differentiation.
* The sign tests alone did not detect omitting centering or interchanging vertical modes. [The revised program](check_contrast.py) recomputes the partition sum and all 50 ordered covariance entries from the spin monomial expansion of each vertical weight. It separately generates the graph and the contrast in this calculation.

## 3. Temperature derivatives

The proof of [Curvature (4)](curvature.md) conditions on the two marked components in opposite orders for the two internal multiplicities. It only adds their expectations. The exterior term enters with a minus sign and a factor of two for the two vacuum currents. The transfer to infinite volume integrates a first-derivative inequality on a compact subcritical segment. The estimate bounds an increase in the slope. It does not give a two-sided bound or convexity of susceptibility. The band concentration conclusion requires the specified bound on the width.

## 4. Short returns

In [Short (1)–(3)](short.md) the small increase in the power on a single row costs part of the gain in the inverse moment. The proof requires $(1-3\eta)(1+\gamma)\ge1+\eta$. The smoothing law at a different shape changes both the scale of the convolution and the number of smaller cells needed to control its normalization. Omitting the latter would give an incorrect length factor. In (9) displacements at zero count as failed returns. In (11) the reciprocity identity sums to infinity if the cap is removed on the infinite lattice. This argument leaves the unsmoothed square of one row open.

## Literature and submissions

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) asks for equality across strictly positive coupling ratios. We used the [Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json), the [research thread](https://openrsi.foundation/openrsi-physics/data/records/threads/PCR-4685.json), the [GitHub issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-627%22) and the manuscripts. The search found ten listed contributions and two further solution issues with this problem number, [#13268](https://github.com/OpenRSI-Foundation/physics-commons/issues/13268) and [#13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269), both awaiting review at the check. The former concerns sharp high-temperature comparisons. The latter gives stronger spatial decay at the isotropic point. Its reflection signs and transfer argument are inputs to the contrast note, which treats two equal couplings with arbitrary third coupling. The earlier off-diagonal shear in [#8668](https://github.com/OpenRSI-Foundation/physics-commons/issues/8668) and [#13265](https://github.com/OpenRSI-Foundation/physics-commons/issues/13265) has different reflection signs.

[The earlier four-step estimate](../width-comparison/four.md) already controls inverse moments and normalized squares after two or more transitions. The present short-return result concerns one row raised to a power slightly above one, smoothing by a second shape and a truncated reciprocal. Its usefulness for universality still depends on comparing the two conditional laws. The curvature result instead estimates the rate at which the thermal slope can increase. The new one-plane bound compares critical axis rows with subcritical lengths without identifying any two axes.

For the external search we examined the most recent 55 of 71 arXiv API matches sorted by submission date for

~~~text
ti:ising AND (abs:"random current" OR abs:"random currents" OR abs:"anisotropic" OR abs:"three-dimensional") AND (cat:math.PR OR cat:math-ph OR cat:math.MP)
~~~

We also made targeted searches on susceptibility derivatives, critical two-point bounds, anisotropic Hessians and unequal couplings. The following distinctions matter.

* [Duminil-Copin and Panis, Lemmas 2.3–2.5 and (2.28)](https://arxiv.org/pdf/2404.05700#page=14) are the basis for the folded argument. In particular the usual isotropic bound on $\eta$ is prior work. The joint restriction here allows inequivalent axes and lower logarithmic envelopes. [Universal rotational invariance](https://arxiv.org/pdf/2611.35889#page=4) uses cubic symmetry. The unequal-coupling question is explicitly discussed in [Open Question 7.2](https://hexagonmath.org/pdf/2612.04098v2#page=20) and [the discussion of equal couplings](https://hexagonmath.org/pdf/2612.04100v2#page=21).
* The [asymmetric critical curve](https://arxiv.org/abs/2404.07079) concerns the location of the phase boundary. The [arithmetic construction, Appendix E](https://arxiv.org/pdf/2612.31314#page=77) discusses anisotropic pressure expansions. A common variation of two equal couplings differs from a signed split of that pair. We found no corresponding uniform spatial covariance tail or shape modulus in these works.
* The [single-point current identity (A.10)](https://arxiv.org/pdf/1912.07973#page=50) and [switching lemma](https://arxiv.org/pdf/1502.03050#page=12) are earlier inputs. The [critical one-arm estimate](https://arxiv.org/abs/2612.12311) and [supercritical double-current sharpness](https://arxiv.org/abs/2610.20583) have different observables or temperature regimes. For the width consequence we used the inverse differential estimate based on [Aizenman and Fernández (5.31), Appendix A](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=42).

The search did not identify a result covering these four statements in the stated generality. This is a bounded search, with no priority guarantee. The [work log](log.md) and [test transcript](check_output.txt) give the reproducibility details.

### Prior curvature bounds

The [corrected monotonicity theorem for Ursell functions](https://arxiv.org/pdf/2611.09151) already yields the mixed derivative inequality with coefficient one in place of each $c_j$. See the comparison at the beginning of [Curvature](curvature.md). The disjoint-component factorization is also explicit in [§8.2 following (34)](https://hexagonmath.org/pdf/2612.01421v1#page=17). The curvature contribution concerns the internal copy counts, the signed edge identity and the strict improvements $c_j$ in the derivative and local interval bounds. We make no novelty claim for the weaker estimates with $J_\Sigma$.
