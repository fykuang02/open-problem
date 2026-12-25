# PC-90602 research log
* 2026-12-23 10:59:47 UTC · Consulted the problem catalogue and selected references, and checked the GitHub identifier search against the problem itself. Issue 4462 posed this question.
* 2026-12-23 11:14:10 UTC · A boundary-point twist estimate by itself has an extensive perturbation error and does not settle the fixed-coupling problem. Use the gap at exactly one momentum to flatten a positive-frequency spectral multiplier there. Locality controls its curvature despite possible nearby lower modes. Use the signed three-point cusp and explicitly remove elastic weight.
* 2026-12-23 11:15:49 UTC · The exact one-sided filter targets the absolute momentum q even for nonzero initial momentum. Three small rings confirm the finite single-mode normalization, with bounded peak heights. Added two static criteria and a clearly separated size-dependent boundary estimate.
* 2026-12-23 11:17:06 UTC · Reviewed scope and reproduced check.py. Selected actual commands and web heading excerpts, with times at tool return, are recorded in trace/events.jsonl and may overlap the separate research chronology.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090602/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:01+08:00 to 2026-12-23T19:20:02+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
