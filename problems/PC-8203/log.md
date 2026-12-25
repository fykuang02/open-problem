# PC-8203 · 23 December 2026, UTC+08

18:08–18:12  Read the catalogue and requested a check of public GitHub submissions, including both padded and plain identifiers. Read the relaxation-time TASEP question on a finite interval. Target finite-time transfer to one-point distributions by two-sided comparisons.
18:20:04  Read finite-volume KPZ papers and stationary normalization in arXiv:1104.5089. The transpose of the left-current tilt at a product fugacity is a reversed TASEP. Distribute the tilt over several cuts and use product step data. Need uniform integrability on relaxation scales by controlling the reversed mean.
18:21:28  Completed stationary ratio and uniform mean estimate. Time reversal identifies the entropy cost of the tilted path measure, giving uniform integrability. Verified 1,530 tilted matrix entries and the stationary current ratio in exact arithmetic with python -I -B -X utf8 check.py.
18:24:39  Checked the numbered equations in the original paper. Corrected the citation to (2)–(5), including the current ratio (5).
18:32:41  Extended one-time tightness to the product line using an entry-rate comparison of all integrated currents. Rechecked the sign and normalization in (2).
18:33:30  Final check using python -I -B -X utf8 check.py reproduced output.txt line by line. No earlier problem issue was found in the search snapshot.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008203/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:45+08:00 to 2026-12-23T18:48:45+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
