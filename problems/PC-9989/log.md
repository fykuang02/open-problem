- 2026-12-24T05:50:15.1270070+08:00 Read the card, issue #2858 and Titov's pinned proof. Target the small-noise order on strips of width w. Simply summing his gap bound costs an extra log(1/p) in the exponent. Group columns in cells of length ceil(1/lambda), lambda = -log(1-p), count gaps between occupied cells, charge the interior choices to harmonic covering. For a lower bound split horizontally above the width scale before using his square construction.
- 2026-12-24T05:51:01.9573783+08:00 Read King Corollary 2, Nelson et al. and related noisy-circuit and Gibbs abstracts. Revised the upper argument to one signed insertion per whole cell, with normalized 2-norm at most 10^(w ell/2). Use scale D=d/ell, connection radius ceil(2D)+1 and gap penalty exp(-(g-1)/36). Chose log D ≥ 120 w ell for transparent constants. The horizontal splitting lower bound costs exactly 2Ls extra hits for s scales.
- 2026-12-24T05:52:20.6565607+08:00 Ran python -I -B -X utf8 check.py. All 12 layouts at p=1/50 passed the rational NPT check, including w=8, L=128 with 4609 hits, and 15696 covering tests passed. Finished both proofs, retaining general unital initialization in the lower example.
- 2026-12-24T06:09:38.5446711+08:00 A repeat run reproduced output.txt. Retaining the negative boundary correction in the exact token count extends exponential width growth to every fixed noise in the strict interior of #2858's planar sufficient range. Added this sharpened consequence.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009989/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:52+08:00 to 2026-12-24T06:10:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
