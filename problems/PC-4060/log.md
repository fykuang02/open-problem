# Research record for PC-4060

2026-12-30T03:56:04+08:00 · Read the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004060/), the latest saved contribution listing, the all-status issue search and the files of earlier [#4396](https://github.com/OpenRSI-Foundation/physics-commons/issues/4396). The grade A belongs to that earlier contribution. Its conclusion is not an assessment of the extension here.

2026-12-30T03:57:34+08:00 · The accepted argument #4396 uses a Fourier cutoff. Test an ordinary sharp spatial cutoff by comparing two radii separated by a fixed small width. Spatial stationarity gives an averaged two-shell frequency via ergodic projection, even without mixing. Compare to the smoothed prescription separately.

2026-12-30T03:58:44+08:00 · A stronger exclusion works in arbitrary dimension using a fixed box straddling a distant sphere. Condition on one exterior and a fixed count in that box. The conditional density permits a particle on either side of the spherical boundary. For convergence in the opposite regime compare the sharp sum to the smooth one by a Fourier transform of the ball discontinuity.

2026-12-30T04:02:41+08:00 · The numerical shell arrangements have relative difference tending to one, and the frequency-shell product is summable as long as d−s<d+1. Kept the intermediate higher-dimensional interval open. Positive and negative conclusions concern a fixed common cutoff center.


2026-12-31T00:31:54+08:00 · Following [the review of #15039](https://github.com/OpenRSI-Foundation/physics-commons/issues/15039#issuecomment-8224469891), read [Pei](https://arxiv.org/pdf/2609.28503), Theorem 1.3, (9), Corollary 1.4 and Lemma 5.1, and [Dereudre, Hardy, Leblé and Maïda](https://arxiv.org/pdf/1809.03989), Theorem 2.1(B) and (2.17). Compared the definitions by integrating the unit background explicitly. Derived the mean-square tail upper bound from the interval variance and the matching lower bound by conditioning in a small interval across the endpoint. The earlier convergent regimes are now credited both at the opening and in the threshold statement.


2026-12-31T00:32:07+08:00 · Ran python -IB check.py. The shell and dyadic checks passed, along with eight background and finite-interval discrepancy checks at exponents 0, 0.2, 0.5 and 0.8. These tests check deterministic ingredients only.
