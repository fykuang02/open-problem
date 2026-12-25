# PC-2850 research log

Selected research events in UTC. The accompanying machine-readable trace records calls and results, with web responses reduced to extracted URL samples. These samples can include search hits that were not relied on or links that failed to open. Sources used for the argument are linked in the manuscript.

2026-12-23 17:14:52 UTC  Looked up the statistical conjecture and elliptic finite-gap literature. Test ergodicity without mixing against late-time recurrences.

2026-12-23 17:23:52 UTC  Checked the random-periodic interpretation and equations (22)–(23) in the primary source. Read Biondini et al. on the dn spectral curve, then checked the AKNS product identity and nonspecial divisors in Gesztesy and Ratnaseelan. The mass formula on the full Jacobian avoids assuming disjoint vertical conjugate cuts.

2026-12-23 17:25:53 UTC  Derived the uniform small-τ bound with shrinking analytic radius and checked the curvature using direct differentiation of the complex field. The two distinct tests concern single observation times and windows proportional to the slow length, leaving typical-time gas behavior open.

2026-12-23 17:33:46 UTC  Matched the card URL with the local catalog snapshot, rechecked the submission search and reproduced output.txt from a separate Python process.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002850/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:25+08:00 to 2026-12-24T01:35:26+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
