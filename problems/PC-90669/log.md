# PC-90669 · Research record, 23 December 2026 UTC

* 2026-12-23 12:29:13 UTC. The target saturation is not known dynamically. Rotate only the interval by a local Schrieffer–Wolff generator, preserving entropy exactly. Positivity of the rotated defect energy gives the sharp leading logarithmic coefficient in an upper bound for the entropy density.
* 2026-12-23 12:29:13 UTC. For the rate remove the exterior bond midway across buffers, use commuting Ising evolution to keep the propagation speed independent of Delta and telescope conditional entropies from the outside inward to remove any volume factor.
* 2026-12-23 12:30:33 UTC. Exact open-interval checks first exposed a four-site exception: two exchanges can flip the entire alternating string. The proof uses a spare untouched site in the interior projection, treating a bounded number of end and short-interval terms separately. Tests through seven sites passed with that restriction.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090669/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:47:59+08:00 to 2026-12-23T20:48:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
