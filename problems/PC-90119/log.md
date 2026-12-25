# PC-90119 working log · 24 December 2026, UTC+08

* 01:10–01:20. Read #1746, its fixed PDF and its discussion of earlier finite-size tests. The previous conditional argument requires every compressed moment. Considered separating the positive and negative frequency parts of a normalized interaction by a spectral filter.
* 01:24–01:26. Checked the source literature on echo statistics and locality. A nonunitary ordered exponential is hard to bound when the fluctuation generator is extensive. Commuting its lowering part through a unitary instead gives a contractive matrix ODE. The leakage of a commutator average can itself be controlled by a second frequency filter. This avoids assumptions about the rank or the size of the internal mean. Keep the dependence on a possibly shrinking isolation gap.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090119/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:25+08:00 to 2026-12-24T01:35:26+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
