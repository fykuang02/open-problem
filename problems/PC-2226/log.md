# PC-2226 research log
* 2026-12-23 10:59:41 UTC · Consulted the problem catalogue and selected references, and checked the GitHub identifier search against the problem itself. No submission addressing this problem was in the supplied search.
* 2026-12-23 11:03:15 UTC · Compared finite-ring spectral assumptions of arXiv 1907.13392 with an infinite-volume test. Use a single translated finite defect orbit to detect the incompatibility of generic hopping with any uniformly localized complete change of basis. The limiting change need not coincide with the old one.
* 2026-12-23 11:05:37 UTC · Finished the compactness proof in the infinite defect representation. Checked explicitly that a dressed nearest-neighbor perturbation has a nonconstant Fourier multiplier. The result concerns uniform norm localization of complete bases, leaving typical-state memory unresolved.
* 2026-12-23 11:16:56 UTC · Reviewed scope and reproduced check.py. Selected actual commands and web heading excerpts, with times at tool return, are recorded in trace/events.jsonl and may overlap the separate research chronology.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002226/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:01+08:00 to 2026-12-23T19:20:01+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
