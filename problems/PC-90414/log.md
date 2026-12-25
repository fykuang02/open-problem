# PC-90414 research log

Selected research events in UTC. The accompanying machine-readable trace records calls and results, with web responses reduced to extracted URL samples. These samples can include search hits that were not relied on or links that failed to open. Sources used for the argument are linked in the manuscript.

2026-12-23 17:14:52 UTC  Identified #4052 and #3660 as prior work. Check a different contraction argument on the finite Fourier support using a second derivative.

2026-12-23 17:17:42 UTC  Read the pinned proposal and Qian's full manuscript. The demodulated branch polynomial has half bandwidth in the output variable, and the binary branch average is an orthogonal Fourier projection.

2026-12-23 17:19:16 UTC  Checked the rational contraction and final exponent. Verified the spin-one rotating frame and four-step covariance numerically, and checked joint Fourier orthogonality across the branch index.

2026-12-23 17:33:53 UTC  Matched the card URL with the local catalog snapshot, rechecked the submission search and reproduced output.txt from a separate Python process.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090414/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:26+08:00 to 2026-12-24T01:35:26+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
