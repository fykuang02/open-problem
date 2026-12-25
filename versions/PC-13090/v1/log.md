# PC-13090 · Research record, 23 December 2026 UTC

* 2026-12-23 11:40:59 UTC. Read #3012 and #5189 with their proofs. The length-D return case is still open in the latter. Test a cyclic companion basis, then exploit rank-one shifts and an interpolation in spectral ratios.
* 2026-12-23 11:41:50 UTC. For a delayed rank-one return, a characteristic polynomial with no common rotation becomes simple after a scalar rank-one shift, including the D-th powers of its roots. Insert repeated D-step returns and use two nested Vandermonde interpolations. Checked exact rational product spans for companion pairs through dimension six and compared to a periodic control.
* 2026-12-23 11:58:21 UTC. Pushed the argument beyond two generators. If either D-step endpoint space has dimension at least three, growth already suffices. A nontrivial characteristic rotation with a nonscalar D-th power forces every letter to preserve the cyclic grading. In the remaining scalar case the two endpoint spaces constrain all cyclic offsets simultaneously. The delayed flag reduces them to a single offset with at least two available columns.
* 2026-12-23 11:59:47 UTC. Checked the scalar-pencil mechanism on three-generator examples through dimension six. Normalizing exact words by the inverse power of a cyclic letter rotates both the row and column supports. A trace derivative forces two active residues, allowing each successive matrix unit to be built in D-1 positions.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013090/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:49+08:00 to 2026-12-23T20:02:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
