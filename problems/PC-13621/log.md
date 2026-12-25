# PC-13621 · 23 December 2026, UTC+08

18:53–18:58  Read the new project instructions, catalogue and contribution lists. Checked the public issue search snapshot. Verified the corrected Gaussian sampling protocol and the earlier challenge #3491. Plan to derive a deterministic sound decomposition, width bound and large-volume estimate under the actual sampling law.
19:13:11  Checked the revised flat sampling rule against Lepri, Livi and Politi §4.2. The long-wave force is the third Gaussian chaos initially. Target a finite-time white-noise fluctuation field with temporal covariance from the nonlinear stress, the exact leading coefficient, and deterministic necessary saturation-time lower bounds. Must control the two random shell normalizations.
19:16:15  Proved a local sign-flip estimate for the shell-scaled Gaussian input. A reserve of separated sites smooths the joint empirical quadratic and quartic sums, so flipping a remote block costs O(L^(-1/2)) in projected total variation. A deterministic cone using the total energy then excludes Brownian bridge roughness before c L^(3/4). For fixed time the large-volume field has a white spatial limit and exact nonlinear-stress temporal covariance.
19:19:04  Completed fixed-time limit and three distinct increasing-time lower bounds. The same-site width has a linear sign-dependent term because P_i and u_i sit on opposite sides of their differences. Rechecked its sign and both quadratic coefficients by Gaussian quadrature in python -I -B -X utf8 check.py.
19:21:13  Final replay matched the four quadrature cases. Reviewed separate equilibrium targets, the conditional smoothing argument and the correct lattice offsets.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013621/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:03+08:00 to 2026-12-23T19:20:03+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
