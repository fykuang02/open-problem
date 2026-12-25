# Research log · PC-90231 · 24 December 2026 UTC+8

05:49–06:01. Checked the problem and the accepted proof #2475 against its fixed manuscript, especially the pointwise determinant formula (2), two-switch cost and tie exclusions. Consulted Shapiro and searched for pseudospectral results. Goal is to identify the singular values carrying the full switching loss. A formula for each branch from prefix cofactors would require moving subarc endpoints and control near ties. Instead target the product and a sharp lower edge for all remaining singular values.

06:01. Delete one coordinate per crossing. Use imaginary-part estimates on each side and transfer across a square-root length strip to prevent concentration on the deleted subspace. For the bulk logarithmic product, bound small-value counts by discarding strips of width proportional to the singular value and using ellipticity elsewhere. Verify rare singular values with high precision, since a direct double-precision SVD can lose them.

06:02. Use Taylor jets in powers of the mesh square root. After Gaussian conjugation the leading operator differentiates polynomials, so no solvability condition remains. For the integrated logarithm use frozen blocks of square-root length and a rank estimate. Ran python -I -B check.py. The two-crossing loss at 768 was 0.032725 versus 0.020055 asymptotic, with substantial finite-size drift. Recurrence log determinants at 130 and 220 digits agreed to 1e-10.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090231/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:53+08:00 to 2026-12-24T06:10:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
