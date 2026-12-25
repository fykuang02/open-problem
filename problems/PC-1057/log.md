# PC-1057 research log

* 2026-12-23 12:25:34 UTC · Reviewed the question, the list of recorded solutions and source-paper metadata. Issue 426 treats reversals and dephasing in a matched chain.
* 2026-12-23 12:35:08 UTC · Compared issue 426 with Miles et al. Appendix C. The bare continuant and its second moment are prior. I will use exact inverse-corner bounds and determinant-squared importance sampling of programmed detuning signs for the actual singular value, retaining arbitrary fixed real bond mismatch.
* 2026-12-23 12:46:26 UTC · Verified exact inverse-corner estimates with arbitrary fixed bounded real mismatch and the determinant-weighted sign sampler. Checked settings through length nine by enumeration. These are prospective calculations with no new experimental data.
* 2026-12-23 12:48:27 UTC · Rechecked the local prior-issue list and proof scope. Repeated the script and matched output.txt. Selected actual commands, results and web heading excerpts are recorded in trace/events.jsonl with tool-session times.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001057/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:00+08:00 to 2026-12-23T20:48:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
