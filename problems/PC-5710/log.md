# PC-5710 working log · Beijing time, 24 December 2026

* 01:39–01:44. Read the issue index and the two prior results #2572 and #4390, then retrieved their pinned proofs. The latter embeds a small nearly defective shift in a prescribed cloud, at cost in the length exponent. A directed copying process alone does not give independent control of all poles.
* 01:44–01:46. Looked up spacing diagnostics and the finite Blaschke model. A compressed shift can realize the entire point cloud. Its two defect directions allow a bounded-width local realization. The boundary kernel provides the slow probe, and the origin kernel has a nearly constant boundary density. The angular derivative supplies the memory time. Test with circular as well as asymmetric simple pole lists.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005710/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:51+08:00 to 2026-12-24T02:05:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
