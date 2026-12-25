# PC-3629 research log
* 2026-12-23 10:59:39 UTC · Consulted the problem catalogue and selected references, and checked the GitHub identifier search against the problem itself. No submission addressing this problem was in the supplied search.
* 2026-12-23 10:59:48 UTC · Fixed-field projection question. Use a tower of narrow zero-longitudinal-field energy states rotated in real time. A uniform bound on the collective Y fluctuations would allow a packing bound on every exact energy eigenspace, without choosing trial amplitudes for the meson.
* 2026-12-23 11:01:17 UTC · Verified the Pauli sign, free-sector dispersion and triangular spectral filter numerically. The collective fluctuation estimate follows from a quadratic bound on the tilted reference energy and a local double commutator. Extending to a finite-depth dressing by testing drift on either homogeneous background avoids assuming a finite total number of virtual pairs.
* 2026-12-23 11:02:27 UTC · Completed the zero-field excitation bound and a separate finite-depth dressing criterion. Kept the large-separation support assumption distinct from a mere first-moment bound when only one vacuum is tested. No continuum conclusion.
* 2026-12-23 11:17:02 UTC · Reviewed scope and reproduced check.py. Selected actual commands and web heading excerpts, with times at tool return, are recorded in trace/events.jsonl and may overlap the separate research chronology.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003629/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:01+08:00 to 2026-12-23T19:20:02+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
