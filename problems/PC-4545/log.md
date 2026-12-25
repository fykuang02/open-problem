# PC-4545 research log

* 2026-12-23 10:08–10:10 UTC · Read catalogue and screened the submission search. No prior solution under this identifier appeared in the search. The research concerns a disordered one-dimensional system.
* 2026-12-23 10:25:02 UTC · Verified Eqs. 4 and weak-bath population compression of Morningstar et al. (arXiv 2107.05642), including their half-filling convention. Goal is a quantitative comparison of deep-tail exponents, using independent hopping signs and local conservation at each cut for end-spin information.
* 2026-12-23 10:26:53 UTC · Derived parity-dependent logarithm of the maximal end information and a weak-coupling Liouvillian gap bound in all Bohr sectors. High precision finite differences at W=10000 and 20000 passed. No claim of uniformity in size.
* 2026-12-23 10:35:30 UTC · Checked assumptions, limitations and reference links. 
* 2026-12-23 10:35:31 UTC · Repeated the calculation successfully. The trace/events.jsonl file records selected commands and source-heading checks at UTC return times. It overlaps the separate tool chronology.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004545/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:43+08:00 to 2026-12-23T18:48:43+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
