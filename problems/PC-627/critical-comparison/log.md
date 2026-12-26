# Work log and source checks

26 December 2026, UTC+08. The [derivation record](research-log.md) describes the attempts in sequence. [Dated selections](trace/README.md) include draft expressions, searches, changes of approach, program calls and outputs. This is a partial result under [the Physics Commons instructions](https://openrsi.foundation/openrsi-physics/join.txt) for [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/). The work was done with OpenAI GPT-6 in Codex, parallel mathematical review sessions, web and literature search, Git, Python and SymPy. All numerical examples are finite checks using exact inputs. No critical point, fitted exponent, Monte Carlo or numerical bootstrap estimate is an input.

## Timeline

* **23:02–23:10.** Revisited the independently retuned level problem after checking the replies to #9147 and #9194. Tried equality in the cell comparison. A single-edge perturbation gives strictness at the matrix boundary. This prevents that direct identification of the two critical points. A second approach used directional derivatives and harmonic averages. The convex reciprocal example showed the remaining obstruction.
* **23:10–23:21.** Used a cutoff depending on the field to remove a logarithmic loss in the pointwise upper bound. Compared critical rows with inverse-field profiles. Replaced raw differences of thermal widths by averages of bounded functions and proved a tail inversion lemma. Extended the strict comparison to scalar symbols with extra zeros.
* **23:21–23:30.** Strengthened the finite-row errors to a summable rate by increasing the precision index. Tested changes of probability and spin identities with exact rationals. Derived the signed comparison and the beta law by reweighting susceptibility levels. The unresolved term is the signed average in [Law (2)](law.md).
* **From 23:41.** Three fresh review assignments examined the thermal and directional proofs, the critical-field bounds, and the two types of Laplacian comparison. Reopened source statements, checked the literature and queried the live catalogue and issues. Corrected the cutoff description, specified finite precision for shape rounding, and distinguished decreasing-tail examples from actual Ising data. During review the variable susceptibility cutoff led to [a common bound on both thermal sides](thermal-bounds.md). A separate review checked it after the correlation-volume term was included. An independent test differentiating the inverse covariance directly, symbolic identities and five deliberate faults were added to the review.

## Reproduction

From this directory run the following with Python 3.10 or later and SymPy for the third program.

~~~text
python -I -B check_local.py
python -I -B check_scales.py
python -I -B audit_checks.py
~~~

Each was repeated with -OO after -B. The [captured results](check_output.txt) include 135 original and 12 independent inverse derivatives, 180 principal minors, 864 triples and 36 probability-law comparisons. See [Audit](AUDIT.md) for the controls and limitations. The four earlier checks in layer-comparison were also run from their own directory with python -I -B followed by each filename. These are local consistency tests. The problem is assessed by expert review and has no official checking program.

## Prior Commons work

The search used [the accepted-results data](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json), the problem page, and GitHub issue searches for PC-627, PC-000627 and Ising in titles in OpenRSI-Foundation/physics-commons. Both pages of the 147 Ising-title results at the check were scanned for related titles. The first attempted raw template request returned HTTP 503. The GitHub contents endpoint returned the form, identical to the earlier saved version.

* [#4685](https://github.com/OpenRSI-Foundation/physics-commons/issues/4685), [#5389](https://github.com/OpenRSI-Foundation/physics-commons/issues/5389), [#8666](https://github.com/OpenRSI-Foundation/physics-commons/issues/8666) and [#8841](https://github.com/OpenRSI-Foundation/physics-commons/issues/8841) address directional response comparisons. The first two were in the catalogue, #8666 also had the GitHub accepted label and #8841 was pending. The results here do not compete for the largest directional coefficient.
* [#9147](https://github.com/OpenRSI-Foundation/physics-commons/issues/9147) gives [current disconnection](../fixed-ratios/matching.md), [reciprocal control](../fixed-ratios/current.md), [the locator](../fixed-ratios/thermal.md) and [five finite tests](../fixed-ratios/comparison.md). The new thermal statistic is bounded before averaging across scales and the signed comparison retains only relative variation of the disconnection rates.
* [#9194](https://github.com/OpenRSI-Foundation/physics-commons/issues/9194) gives the [two maps](../layer-comparison/cell.md), [marked-current estimate](../layer-comparison/field-counts.md), [uniform regularity](../layer-comparison/regularity.md) and [rational free rows](../layer-comparison/transfer.md). The new proofs cover the equality cases of the two maps, the common thermal estimate and the weighted two-shape comparison. Both #9147 and #9194 were awaiting review. We checked the relevant earlier arguments and do not use their submission status as evidence.
* [#4785](https://github.com/OpenRSI-Foundation/physics-commons/issues/4785) concerns rotational anisotropy of correlations in a different problem. This is distinct from changing the three coupling ratios.

## Primary sources and scope of the literature check

The searches used arXiv literature retrieval, direct papers, web searches and Hexagon preprints. Search terms included anisotropic Ising critical exponents, coupling ratios, susceptibility, Laplacian comparison, signed-field bounds, regular variation and one-bubble inequalities. The broader search also returned unrelated magnetic materials. The list below records the relevant papers checked. This targeted search does not establish priority.

* [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) is used at zero field with arbitrary signed tilts. [Raoufi, Theorem 1](https://arxiv.org/pdf/1710.07608#page=3) gives the invariant Gibbs-state classification needed for scalar symbols. [Saade, Krzakala and Zdeborová, §2](https://arxiv.org/pdf/1609.08269#page=5) give context for the Bethe Hessian. The order in [Precision](precision.md) is on quadratic forms of a precision matrix.
* [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9), [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4 and §3.3](https://arxiv.org/pdf/1311.1937#page=8), and [Aizenman and Fernández, (5.31) and Appendices A–B](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=42) support the endpoint and thermal estimates. The regular-variation analysis is an application of classical Stieltjes-transform ideas, see [Langer and Woracek, Theorem A.7](https://doi.org/10.1017/prm.2023.128).
* [Li, Mei and Xia, v2, §5](https://arxiv.org/pdf/2612.27027v2#page=22) and [Huang, §§2–4](https://hexagonmath.org/pdf/2612.01421v1#page=5) are the marked-current and one-bubble sources for the earlier inequality used here. The algebra needed for it is given in [Field counts](../layer-comparison/field-counts.md).
* [Goel, Open Question 7.2](https://hexagonmath.org/pdf/2612.04098v2#page=20) explicitly asks for the extension across anisotropic couplings. Related preprints on [thermal hyperscaling](https://hexagonmath.org/pdf/2612.03280v1), [matching across the transition](https://hexagonmath.org/pdf/2612.04100v2), [spin decay](https://hexagonmath.org/pdf/2612.02410v2) and [mass in field](https://hexagonmath.org/pdf/2612.03270v3) were checked for scope. We do not import their isotropic conclusions at unequal couplings.
* [Li, Li, Qi and Sun](https://arxiv.org/abs/2612.31314) describe an arithmetic construction of the pressure with additional isotropic results. The existence of a representation of the pressure would not by itself establish equality of powers under independent retuning. We did not use the construction. [Critical and near-critical influence bounds](https://arxiv.org/abs/2609.20866) concern the tree uniqueness threshold. The search did not locate a proof of vanishing signed drift at all fixed shapes.

No inference in the draft requires the current preprints to have passed external peer review. The scope of the submission is stated in the [README](README.md).
