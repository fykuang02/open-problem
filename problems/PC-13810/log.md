# PC-13810 research log, 23 December 2026, UTC+08

- 16:34:24. Checked the listed background and two December proofs of the four-dimensional upper bound. No PC-13810 submission found. Focus on d at least five. A single separable two-dimensional compression suffices. Test an obstruction based on the real Plücker degree and the antisymmetric block map. Goal includes full operator Schmidt rank by bounding the tail rather than requiring exact invariance.
- 16:35:26. Derived two different rank criteria, one using the odd-degree Plücker Grassmannian and one using the rank-two determinantal variety. Built a 5 by 5 Tiles witness example with rational perturbation. Ran python -I -B check.py. The realignment ranks were 21 and 25, with skew ranks 6 and 10, both witness traces negative. The latter uses the tail estimate. Inspected a quantitative extension by replacing an off-diagonal skew block with positive product terms.
- 16:36:36. Completed the proof, checked both skew normalizations, protected the equation tags from alignment errors and verified the determinant degree factor at dimensions 3 and 5. The argument needs one compressible plane and leaves general high-rank PPT states open.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013810/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:56+08:00 to 2026-12-23T16:57:57+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
