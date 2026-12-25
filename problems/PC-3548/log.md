# PC-3548 research log

* 2026-12-23 12:25:32 UTC · Reviewed the question, the list of recorded solutions and source-paper metadata. The earlier result is issue 4255.
* 2026-12-23 12:32:12 UTC · Read issue 4255 proof sections 1 to 4. Found two local alternatives in the periodic forward-scattering measure with count two and equal weights but a one-third difference in reverse amplitude score. Conditional variance can be propagated through each fixed harmonic. This addresses the thermodynamic validity of the proposed quasimodes.
* 2026-12-23 12:46:26 UTC · Derived the variance lower bound on all fixed periodic harmonics and compared it with exact fixed-window spectral and time-averaged return bounds. Computed the first mode for even chains through length 14. Peak values remain open.
* 2026-12-23 12:48:23 UTC · Rechecked the local prior-issue list and proof scope. Repeated the script and matched output.txt. Selected actual commands, results and web heading excerpts are recorded in trace/events.jsonl with tool-session times.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003548/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:00+08:00 to 2026-12-23T20:48:01+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
