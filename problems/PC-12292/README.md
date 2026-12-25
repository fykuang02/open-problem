# Critical energy correlations in weakly perturbed Ising rectangles

Candidate solution to [Physics Commons PC-12292](https://openrsi.foundation/openrsi-physics/commons/p/PC-012292/). On the critical branch of the cited September 2026 preprint we obtain the nearest-neighbor answer times one normalization per energy. This addresses the rectangle case of [Giuliani, Open problem 1](https://arxiv.org/pdf/2110.09372#page=23). The finite cylinder was treated by [Antinucci, Giuliani and Greenblatt](https://arxiv.org/pdf/2006.04458). The rectangle has four corners, outside the smooth-domain result of the preprint.

## Reading order

1. [Statement, proof and dependency list](solution.md). The comparison has a power rate relative to the finite reference model. It handles actual-domain and infinite-plane subtraction separately.
2. [Reference fields](pure.md). This specifies the normalization and conformal covariance. The product with each mean removed differs from the joint cumulant already at order four.
3. [Local map](local.md) and [corner estimates](corners.md). Exceptional inputs occupy only a bounded number of neighborhoods per rooted block. Their contraction uses a positive exponent of any size. [Annulus estimate](annulus.md) gives the probability comparison.
4. [Further consequences](extensions.md). These include separated rectangular holes, ratios for a reversal of the sign on a boundary component, and conditioning a bounded number of distant spins.
5. [Dated work log](log.md).

The argument uses the flat-edge bounds, tuned plane trajectory and singleton theorem of [OpenAI, Conformal universality of bulk Ising correlations under weak interactions](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf). We have not independently established that preprint's radial estimates. The local estimates share material with our calculations for PC-12295 and PC-12299 and are included here. Neither companion result is a prerequisite.

## Reproduction

Run `python -I -B check.py` using standard Python 3.10 or newer with assertions enabled and compare to [check.txt](check.txt). The [script](check.py) sums all 4,096 configurations of a four-by-three rectangle with a small four-spin perturbation, for each of four boundary choices. It checks the mixed source algebra by integer identities in the quadratic number field, including centering at nonzero one-point functions and a simultaneous spin insertion. The finite test uses the unperturbed nearest-neighbor strength and makes no claim about tuning, the power bound or convergence.
