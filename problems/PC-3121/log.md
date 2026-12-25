# PC-3121 · Work log

23 December 2026, UTC+08. Codex research session. These notes record activity separately from the timestamped tool extract.

* 16:22–16:26. Filtered the founding catalog and accepted results using Python. Queried issue titles and bodies via the GitHub search API for both problem labels, including closed issues. No matching submission appeared. The founding page specifies expert review. Read the abstracts of Baur on perturbations and Tanaka on dimensions two and three. Targeted the higher-dimensional local shape problem.
* 2026-12-23 08:33:58 UTC · Computed the constrained second variation by expanding the Helmholtz solutions at a radial graph. Sampled the candidate diagonal coefficients for dimensions two to twenty with SciPy.
* 2026-12-23 08:35:35 UTC · Replaced the exploratory test of 237127 higher modes with a uniform variational comparison of radial profiles. Isolated degree two and computed sufficient large-dimension constants for its sign.
* 2026-12-23 08:36:05 UTC · Reduced the finite arithmetic to the degree-two coefficient in dimensions 3 through 255. The outward-rounded integer checks passed. The large-dimension argument uses a half-line potential comparison with a Neumann cut.
* 2026-12-23 09:00:47 UTC · Reviewed the cluster splitting and the high-frequency variational bound. Checked the normalization of the quotient and the regularity needed for interpolation. Reproduced the stored integer certificate.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003121/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:54+08:00 to 2026-12-23T16:57:56+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
