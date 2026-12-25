# PC-90022 research log

* 2026-12-23 11:38–11:40 UTC · Inspected the catalogue, contributions and initial papers. Issue 1545 gives a sufficient response criterion.
* 2026-12-23 11:55:25 UTC · Read issue 1545 and worked out a different obstruction using time filtering in the full homogeneous chain. Matching two filtered moments inside a Lieb-Robinson cone pushes the seeded spectral packet to widths o(1/r), with an explicit rate given the full-line off-zero spectrum.
* 2026-12-23 11:58:12 UTC · Completed the two-moment comparison, derived the original-order identity and inverse-cost restriction. Numerical checks verify the algebra for finite chains only. Conditional stability at unmatched fields remains open.
* 2026-12-23 12:05:46 UTC · Reviewed scope and reproduced check.py. Selected command results and web heading excerpts, with times from the tool session, are recorded in trace/events.jsonl. The research chronology may overlap this extract.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090022/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:50+08:00 to 2026-12-23T20:02:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
