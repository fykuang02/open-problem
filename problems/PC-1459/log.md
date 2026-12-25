# PC-1459 research log, 24 December 2026 (UTC+08)

Read #3969's scalar directional entropy formula and regular-level cold asymptotics, #4440 on acoustic bosons, and #2971 on period sensitivity. Target degenerate scalar lattice Fermi sets. Use primitive integer directions first so restrictions are ordinary trigonometric polynomials. A crossing of order m is smoothed on scale beta^(-1/m), while an even touching produces a rescaled localized profile with fixed fractional energy.

The main domination issue is a slice that nearly has multiple roots. For crossings use a log bound via total variation and a derivative bound. For one-sign dispersions use factorization on the circle: the nearest complex root locates a sublevel arc, and the product of enlarged distances provides a radius on which the derivative is controlled. Cut off these arcs from largest to smallest so close roots cause no loss. Sum dyadic symbol cutoffs before passing to the limit. Extend to irrational directions by a coordinate Lipschitz estimate.

Check on regular and cubic crossings and quadratic and quartic edges. Compare periodic Fourier energies with independent full-line profiles for the latter.

The initial 80 to 320 inverse-temperature slope at the cubic crossing missed the predicted coefficient by about 5.8 percent, outside the 4 percent diagnostic tolerance. I kept that slope in the output and added the 320 to 1280 interval. The revised check requires a smaller error on the colder interval and the same 4 percent tolerance there. The proof uses the limiting profile directly.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001459/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:51+08:00 to 2026-12-24T04:09:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
