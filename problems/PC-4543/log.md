# PC-4543 research log, 24 December 2026 (UTC+08)

Read #397 on mass of site density spectra from one persistent mode, Luitz–Bar Lev and hydrodynamic ETH background. Target a different observable. Integrate the exact continuity equation in space in a frequency annulus to obtain a current Gram matrix. Its normalized trace is a weighted sum of density mode masses with a uniformly summable inverse-Laplacian tail in one dimension. This suggests a converse and a two-sided current exponent. Bound differences of nearby current vectors by the square root of their separation and use a macroscopic interval to test independence of the residuals.

Check independently by finite sine and Fourier transforms with a non-diagonal density covariance, sampling different frequencies in the same annulus. Include a ring uniform-current offset to test the mandatory subtraction.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004543/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:52+08:00 to 2026-12-24T04:09:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
