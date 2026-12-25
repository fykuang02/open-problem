# PC-12470 · 23 December 2026, UTC+08

18:08–18:12  Read the catalogue and requested a check of public GitHub submissions, including both padded and plain identifiers. Read the zero-pressure transport question. Seek separate controls on the microscopic finite-time mode, acoustic projection and possible renewal process.
18:28:14  Read Dhar–Saito–Derrida on interval profiles and open heat transport, plus open-system response literature and recent FPUT sources. Plan to retain endpoint kinetic variables in the heat projection. Their exact equilibrium resolvent yields a positive contact variational problem. Compare that capacity with the absorbing renewal model using an independent trial potential and residual.
18:29:13  For fixed N, a single high-energy block of duration H^(-1/4) gives exponential Lyapunov drift by scaling to the quartic flow. Endpoint control and compact minorization allow differentiating the stationary law by Duhamel around the explicit equilibrium measure. This avoids interchanging an infinite-volume limit with steady response.
18:30:03  Compared harmonic-chain covariance resolvents to an independent Lyapunov steady response for N=3,6,10 including finite Laplace frequencies. Solved the discrete-duration renewal exit problem up to L=2048 to check injection normalization, direct crossing, beta factors and the stable coefficient.
18:32:03  Completed finite-volume drift, compact minorization, stationary derivative and positive heat-resolvent representation. Added the exit-layer proof and scalar compatibility criterion. Long-time scaling of the deterministic unpinned chain is still open.
18:33:35  Final check using python -I -B -X utf8 check.py reproduced output.txt line by line. Search hit #4116 concerns a three-dimensional pinned crystal. At L=2048 renewal coefficient ratios were 0.988000 and 0.947474.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012470/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:44+08:00 to 2026-12-23T18:48:44+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
