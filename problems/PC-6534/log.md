# PC-6534 research log

* 2026-12-23 10:08–10:10 UTC · Read catalogue and screened the submission search. No prior solution under this identifier appeared in the search. The research concerns a disordered one-dimensional system.
* 2026-12-23 10:13:53 UTC · Studied the hot-bubble argument and compared it with the local-chain question. Aim at the maximum seed length in a joint measurement on disjoint blocks. A Gibbs estimate alone loses a factor sqrt(L) converting to a narrow shell. Use exponential energy overlap across the two cut bonds to recover this factor for the upper bound.
* 2026-12-23 10:15:26 UTC · Obtained a constant-width shell estimate using a small-frequency sinc-square kernel and exponential spectral overlap. Disjoint tilings yield the critical log coefficient via the disorder-averaged reciprocal partition function. Finite checks matched the overlap sum 13.017433499.
* 2026-12-23 10:35:22 UTC · Checked assumptions, limitations and reference links. 
* 2026-12-23 10:35:23 UTC · Repeated the calculation successfully. The trace/events.jsonl file records selected commands and source-heading checks at UTC return times. It overlaps the separate tool chronology.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006534/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:43+08:00 to 2026-12-23T18:48:43+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
