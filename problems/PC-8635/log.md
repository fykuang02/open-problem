# PC-8635 research log

* 2026-12-23 12:25:31 UTC · Reviewed the question, the list of recorded solutions and source-paper metadata. No prior solution is listed for this problem in the catalogue.
* 2026-12-23 12:26:42 UTC · Checked the exact interacting current formula of Cornean, Moldoveanu and Pillet. For identical leads use the weighted difference cancelling the dot lesser function. A lead resolvent compression of the anticommutator generator forces spectral weight on every interior interval in every invariant state.
* 2026-12-23 12:46:25 UTC · Derived strict current for every subsequential invariant time-window state in the identical-lead model. Checked the finite weighted convolution and the creator compression. The estimate does not imply pointwise relaxation.
* 2026-12-23 12:46:51 UTC · A second pass on the current bound gave an explicit positive constant. Bound the dot measure second moment locally. Comparing the real part of its transform at two interior energies then quantifies the spectral mass forced by the lead compression.
* 2026-12-23 12:48:15 UTC · Rechecked the local prior-issue list and proof scope. Repeated the script and matched output.txt. Selected actual commands, results and web heading excerpts are recorded in trace/events.jsonl with tool-session times.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008635/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:00+08:00 to 2026-12-23T20:48:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
