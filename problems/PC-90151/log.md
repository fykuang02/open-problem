# PC-90151 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

19:42  Compare #3661 and the bounded slow-time result with selected mean-current convergence.
19:56:31  The projected entropy discards the conditional law of signed piston velocity and position. Keep its mutual-information term and test the free transport equation away from contact. Weighted endpoint entropy controls a bounded heat test even at small temperature bias.
19:57:51  Near equal temperatures use weighted entropy of the energy marginal and a signed bounded transport test. This yields a gap proportional to inverse-temperature bias times the square of the slow clock, with a finite-window remainder.
19:59:30  The signed conditional KL excess passes 256 discrete tests. Checked that the terminal piston has no right-hand ball and the contact sign is nonnegative. The new loss vanishes as contact depth goes to zero.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090151/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:51+08:00 to 2026-12-23T20:02:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
