# PC-90678 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

20:26  Examine the exact dual normalization of the inverse-square discrete Gaussian chain and the role of boundary conditions.
20:28:10  At the self-dual point the periodic covariance is exactly half the Gaussian one. Compare Dirichlet and ring pressures, integrate the derivative in inverse temperature, and separate the lowest log-cubed frequencies. Use an oversized ring for the converse comparison.
20:29:30  The exact ring trace and the integrated Dirichlet transfer give the threshold lower bound and a dual localized interval. Checked the oversized-ring boundary argument at fixed beta without a temperature shift.
20:41:08  Extend the pressure argument to translated zero-mass windows. A Fourier multiplier bound costs O(r) at scale r. On the localized dual side the limiting stationary covariance is a finite spectral measure, so smooth zero-mass averages vanish even if there is an atom at zero.
20:44:36  Checked the averaged Fourier multiplier estimate on cell integrals of the compact derivative of (1-x^2)^3. Verified the good-shift embedding and the zero-frequency cancellation in the dual argument.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090678/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:26+08:00 to 2026-12-23T20:48:26+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
