# PC-90640 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

19:42  Check the current 1.027 threshold of #5440 against the earlier #5361 and the Poisson-loop problem.
19:50:19  Switch doubles by increasing cyclic separation and pay for the comparison with singletons. The feedback from previously switched pairs is absorbed by a scalar time-dependent multiplier. Exploratory floats suggested a 3 percent proof with a finite-memory walk bound.
19:52:11  Integer certificate passed. Rechecked the dimensions of scaled integer quotients, edge order averaging and the term from moving the cutoff. Verified strict subcriticality at equality. This is a 3 percent result only.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090640/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:53+08:00 to 2026-12-23T20:03:03+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
