# PC-3627 research log, 24 December 2026 (UTC+08)

Read the question and Titov #346, including the single-defect embedded walk and its exponentially weighted susceptibility. Aim to test sharpness for the strengthened variance assumption, which the original macroscopic wall fails.

Construction. Add independent field signs as auxiliary spins in a pure superposition. Store their majority at the fixed probe. Distinct perturbing terms are now uncorrelated, while the record selects a conditional susceptibility of order 1/sqrt(length) times the old one. A maximal partial sum estimate keeps the quadratic remainder bounded. For nonsummable envelopes, use conditional iid signs with a small common bias and the same measurement. The wall itself retains long-range order. No claim of clustering for every operator.

Verification target. Enumerate sign strings and compare the conditional derivative with the walk resolvent. Independently test the biased covariance and centered random-walk estimate. Check the fixed tolerance and the Laplace tail.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003627/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:52+08:00 to 2026-12-24T04:09:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
