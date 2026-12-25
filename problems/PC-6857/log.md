# PC-6857 research log

- 2026-12-24 10:44:16 UTC  Read the problem page and the prior-submission search from the public catalogues and GitHub. No matching earlier solution found. I will separate the noisy and zero-noise questions. At fixed balanced noise, an interval far from the ends has a unital reference evolution. Test whether entropy relaxation and finite propagation force exponentially small bulk density correlations even with interactions.

- 2026-12-24 10:52:54 UTC  Realized that entropy contraction works on an arbitrary restricted noisy CAR region. The commuting projections onto the two Majorana-flip fixed spaces at every site jointly depolarize. Combining their entropy gains with a cut-bond propagation bound avoids a small boundary-rate assumption. For finite-size estimates use a residual certificate from a dual Poisson equation instead of an inverse-gap norm estimate.

- 2026-12-24 10:53:30 UTC  The first dual certificate yielded a valid but loose covariance slope bound 132154361277 / 4294967296 for n=5. It controlled the sign at delta=1/100000, not at 1/200. I will solve the dual system directly at the reported larger noise values and recheck each rounded witness by integer arithmetic.

- 2026-12-24 10:54:39 UTC  Reproduced the three residual intervals by python -I -B -X utf8 check.py with the row-sum bound checked explicitly. In units of 1e-8 the ideal covariance lies between 107572 and 107578. At 1/200 it lies between 59010 and 59017, and at 1/100 between 7949 and 7956. These are finite-chain statements only.

## Independent check

At 2026-12-24T18:43:05+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-006857/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:43+08:00 to 2026-12-24T19:00:44+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
