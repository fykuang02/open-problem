# PC-1145 research log

Selected research events in UTC. The accompanying machine-readable trace records calls and results, with web responses reduced to extracted URL samples. These samples can include search hits that were not relied on or links that failed to open. Sources used for the argument are linked in the manuscript.

2026-12-23 17:14:52 UTC  Checked the dissipation question and the distinction between mean energy and mean dissipation. Test if the integrated profile equation admits a robust perturbation estimate.

2026-12-23 17:21:31 UTC  Read Michelson on steady profiles and Ingimarson, Kukavica and Xu on the L2 absorbing radius. Extended the test beyond profiles to a two-component observable of the filtered field with freely varying local drift.

2026-12-23 17:21:58 UTC  Verified the mean absolute and signed discrepancy bounds at three widths on three exact initial Fourier polynomials. Checked the sublinear defect case and the factor from the energy identity.

2026-12-23 17:33:39 UTC  Matched the card URL with the local catalog snapshot, rechecked the submission search and reproduced output.txt from a separate Python process.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001145/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:25+08:00 to 2026-12-24T01:35:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
