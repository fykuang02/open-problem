# PC-4544 research log

* 2026-12-23 10:08–10:10 UTC · Read catalogue and screened the submission search. No prior solution under this identifier appeared in the search. The research concerns a disordered one-dimensional system.
* 2026-12-23 10:25:03 UTC · Read the review and arXiv 2605.05445, 2510.18545 and 2506.04834. Target a joint microscopic scaling law for spin-memory losses on lengths proportional to W before attempting any near-critical interpretation.
* 2026-12-23 10:29:28 UTC · Established a simultaneous Poisson dimer law for time-averaged memory defects, using growing perturbation order and single-block gap exclusions. Checked the threshold shape symbolically and the two-site normalization in a six-site chain. The critical regime remains open.
* 2026-12-23 10:35:26 UTC · Checked assumptions, limitations and reference links. 
* 2026-12-23 10:35:27 UTC · Repeated the calculation successfully. The trace/events.jsonl file records selected commands and source-heading checks at UTC return times. It overlaps the separate tool chronology.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004544/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:42+08:00 to 2026-12-23T18:48:43+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
