# PC-6273 · 23 December 2026, UTC+08

18:08–18:12  Read the catalogue and requested a check of public GitHub submissions, including both padded and plain identifiers. Checked the listed numerical study. Target an analytic limit law for low-mode ensembles or finite-time flux, including control of the upper-half entropy.
18:24:40  Confirmed the averaging and energy normalization against #4370, and opened Wang et al. and Fu et al. The high half first sees a cubic cascade of degree seven. Target a triangular-array limit of the entropy coefficient via symmetrization and Gaussian replacement.
18:25:41  Found a local-energy bound using exponent 1/2 in space and variable cutoff width of order distance^(2/5). The phase Jacobian has exponential cost in A^(4/11), integrable even with quartic tails. This removes the need to shrink time with volume. Verified signed degree-seven coefficients against an independent sine/cosine evolution to sixth order for N=10,20,30.
18:27:25  Completed the joint small-time and large-volume proof including inverse scale moments, Gaussian pair independence and the entropy correction. No 90% crossing extrapolation. Checked public issue and problem links.
18:33:33  Final check using python -I -B -X utf8 check.py reproduced output.txt line by line. The earlier numerical solution #4370 is linked. Signed counts were 1, 71 and 596.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006273/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:45+08:00 to 2026-12-23T18:48:45+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
