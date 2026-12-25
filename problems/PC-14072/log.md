# PC-14072 working log · 24 December 2026, UTC+08

* 01:10–01:18. Checked the problem, challenge #4739 and Titov's solution #3835. Its collision argument already solves the fixed-block zero-field limit. Read the pinned zero.md. Chose a block whose length increases with the ring, for which fixed-size entrywise convergence is insufficient.
* 01:21–01:22. Searched the Kac quench and equilibration literature. The distances with no arithmetic relations provide a triangular set of exterior variables for a pair of replicas. Generic independence alone misses the example exponent 1/2. For this exponent retain the squarefree distances above L/8 to avoid repetitions of a radical. A separate derivative-zero count and coin argument treats logarithmic windows for every exponent.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014072/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:24+08:00 to 2026-12-24T01:35:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
