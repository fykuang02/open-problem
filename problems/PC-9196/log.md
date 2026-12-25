# PC-9196 research log, 23 December 2026, UTC+08

- 16:43:37. Checked the Commons statement and repository issue search. The target is a pointwise thermodynamic limsup criterion at fixed weak field. Bounds on time averages must distinguish sustained high-contrast recurrences of positive density from sparse oscillations.
- 16:44:50. Reviewed the four cited source abstracts including work on scar perturbations and confinement. Will test local commutator inequalities on open blockade windows, retaining all terms across the support boundary, to bound means over time intervals starting arbitrarily late.
- 16:47:06. A ten-site search found a rational certificate for the mean bound 1/4 throughout |lambda| <= 1/32. Independent integer Bareiss elimination verified all 144 principal pivots and the endpoint term 68387/15625. Separately, a local acceleration identity gives a pointwise lag bound by two consecutive quarter-period integrations.
- 16:48:10. An initial independent finite-ring test excluded legal boundary words by requiring two empty endpoints. Corrected the filter to exclude only adjacent occupied endpoints. Exact row checks now pass for L = 6, 8, 10, 12. The proof distinguishes the uniform mean bound and the pointwise lag constraint from the outstanding persistence question.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009196/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:57+08:00 to 2026-12-23T16:57:59+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
