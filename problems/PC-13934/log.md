# PC-13934 working log · 24 December 2026, UTC+08

* 01:10–01:18. Checked the corrected statement, #3489 and subsequent search matches. The spatial contribution to the crossover time stays macroscopic on a fixed ray. A bound uniform only well inside the cone cannot settle the question.
* 01:27–01:29. Opened the crossover and KPZ papers and looked up detailed balance and quantum belief propagation. A low-frequency expansion with a smooth time test loses sharp endpoints. Instead integrate the imaginary part once and keep the exact thermal convolution. Its even positive kernel only samples microscopic times up to exponentially small tails. Its derivative has a singularity at zero, requiring a separate quantitative estimate for pointwise suppression.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013934/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:24+08:00 to 2026-12-24T01:35:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
