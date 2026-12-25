# PC-4542 working log · Beijing time, 24 December 2026

* 01:39–01:44. Compared the literal labeling condition with the readable variant in #417. Read the original problem and the fixed proof. Exponential rescaling already settles the literal condition. Asked whether discarding a small set of eigenstates could restore stable labels in the rare-clean-interval example.
* 01:45–01:48. The common spectator in the earlier argument needs a second particle sector. Replaced it by a number-preserving orbital swap outside the proposed label's ball. A single clean window only gives a few obstructing modes. To count many of them, combine disjoint windows of slowly growing size with a finite-volume Anderson bound to localize the count.
* 01:48–01:49. Consulted the fractional-moment and spin-chain references. Used one-site spectral averaging on the two possible endpoint ratios to avoid assuming a deterministic common localization prefactor. Convert the mode count to a packing bound in a fixed-weight slice.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004542/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:50+08:00 to 2026-12-24T02:05:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
