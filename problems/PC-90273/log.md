# PC-90273 research record

* 2026-12-23 17:22:29 UTC. Read #2838, including its phase interpolation and the restricted weak-squeezing transfer, and #2860 on fixed real squeezing. To get depth-uniform Taylor coefficients, use a small complex disk. A single Duhamel map for the folded pair-averaging history controls total variation and the discrete gradient without relying on monotonicity.
* 2026-12-23 17:24:55 UTC. The phase interpolation has a regular formula with no division by zero leverage. Complexifying the real-pair matrix gives a compression and its transpose. The determinant, block identities and Taylor coefficient checks passed at nine nonreal profiles. The proof uses only a small disk and gives no central limit theorem.

[Selected tool events](trace/events.jsonl) give UTC timestamps, public searches or lookups, edits and offline check output. Entries are excerpts with local directory names removed. Research notes are separate from tool events.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090273/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:22+08:00 to 2026-12-24T01:35:22+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
