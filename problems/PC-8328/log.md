# PC-8328 · Research record, 23 December 2026 UTC

* 2026-12-23 10:57:09 UTC. Inspected #2957. A ray rate by itself gives no control of widths. Investigate a criterion from microscopic one-dimensional evolution.
* 2026-12-23 11:10:38 UTC. Use a projection on translated single-cell seeds in the space of operator density matrices. A continuous Volterra equation gives a bulk endpoint kernel and a distinct probe response. The moving derivative of the readout convolution differentiates the endpoint, requiring no late-time derivative of the response. Diffusivity follows by contradiction with bounded centred variance and a nonresonance condition.
* 2026-12-23 11:12:39 UTC. Completed the projection and contour implication, including positivity of diffusivity and a derivative estimate for a smooth lattice interpolation. Exact Erlang waiting-time control gives slope 0.502599 at time 51200. This is a check of the renewal step only. No generic Hamiltonian mixing assumption is presented as proved.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008328/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:01+08:00 to 2026-12-23T19:20:02+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
