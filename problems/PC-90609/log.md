# PC-90609 · Research record, 23 December 2026 UTC

* 2026-12-23 10:57:09 UTC. Found complete classifications in #5222 and #5309 after identifying the same residual rotation classes. Investigate component cardinalities, diagonal marking profile and low-energy modes beyond those results.
* 2026-12-23 10:57:52 UTC. The previous proofs settle orbit labels. Marked contacts can only be between consecutive undeleted sites with an empty gap. A Catalan gap substitution counts every component. With one deleted pair the mobile graph is a cycle times a complete color graph. Its cycle length can be quadratic in ring length, giving a fourth-power gap upper bound. Extend to marked cores by a periodic scalar potential and to several pairs by a phase trial state.
* 2026-12-23 10:59:42 UTC. The initial spectral check isolated an N=3 color-mode exception to the first scalar gap. Changed the first positive level to the minimum with s/2. Complete graph enumeration through N=7 for two colors and N=5 for three colors passed all marking polynomials and 296 one-pair spectra.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090609/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:01+08:00 to 2026-12-23T19:20:01+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
