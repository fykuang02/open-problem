# PC-3820 research log, 23 December 2026, UTC+08

* 16:23–16:25. Read the problem and Lieb’s original list (part C), the Heisenberg references on the page and checked previous submissions. No same-number entry in the accepted index or GitHub query under PC-3820 and PC-003820. Verification is by expert review.
* 16:25–16:27. Looked for reflection-positivity bounds with nonuniform exchanges. The constant-field proof works on an alternating bond background. A direct comparison of partition functions costs the total defect strength times inverse temperature and does not give a zero-temperature bound.
* 16:27–16:29. Developed the imaginary-time window test, with an independent real Gaussian field for each block. Trace Hölder gives a cost controlled by a single static field. Dyadic low momentum windows avoid a divergent variance estimate for d=2. Tested the positive-part energy weight on two- and three-dimensional grids and then by the first 300 exact return-probability coefficients. Rounded quadrature values are not used in the argument.

* 16:28–16:31. The first rational estimate target 0.78 for the two-dimensional integral failed. The explicit coarse tail gives 0.789573 after rounding. Changed the target to 0.79 and ran python -I -B check.py. Both dimensions passed, including the final energy margins. Wrote up the comparison, the ground-state time-window estimate, the shell sum and the exact constants.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003820/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:59+08:00 to 2026-12-23T16:57:59+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [check_output.txt](check_output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
