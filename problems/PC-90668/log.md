# PC-90668 · 23 December 2026 (UTC+08)
- 20:29:36. Compare the infinite-temperature current projection to the free XX chain. The commutator with the interaction is a Majorana quartic. At two-particle momentum pi its free energy vanishes with a nonzero current difference. Use a free small-frequency window and a degree-dependent norm bound on the perturbation. Also seek a finite-range integer witness at Delta=1/2.
- 20:34:41. The force restricted by pair momentum has interaction cost squared at most two. The shared-site, three-step transitions need conditional averaging over exterior bits. Length eleven with 165 search steps gives the integer certificate 0.079815, compared to 0.081013 at length ten.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090668/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:01+08:00 to 2026-12-23T20:48:12+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
