# PC-14027 · Research record, 23 December 2026 UTC

* 2026-12-23 12:35:29 UTC. Read the static-versus-Brownian chain question and ordinary SYK discussion. For a quartic chain average the squared commutator over local probes before studying disorder. Sign symmetry eliminates the first Gaussian chaos and all mixed quadratic terms. Permutations leave one radial coefficient per coupling block, accessible through derivatives of the disorder mean.
* 2026-12-23 12:37:29 UTC. Localized the clock derivative by a Duhamel comparison of consecutive finite intervals. Each shell enters once, so independence bounds the average tail even for unbounded Gaussian bonds. The finite-volume derivative bound then implies a temporal transition-width lower bound at any distance, surviving the infinite-chain limit.
* 2026-12-23 12:38:48 UTC. Used Cauchy–Schwarz on the bounded truncation error in the local strength derivative to avoid independence assumptions for the score and outer shell. Verified the odd-overlap count, the early-time variance, the norm and shell constants. Distinguished the projected Gaussian correction from a complete stochastic front equation.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014027/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:47:58+08:00 to 2026-12-23T20:47:58+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
