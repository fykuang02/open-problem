# PC-1662 research log

Selected research events in UTC. The accompanying machine-readable trace records calls and results, with web responses reduced to extracted URL samples. These samples can include search hits that were not relied on or links that failed to open. Sources used for the argument are linked in the manuscript.

2026-12-23 17:14:52 UTC  Studied the backward resolvent, comparing the cited work with the constant-speed triangular family. A line integral around each time strip separates the self-interactions from crossings.

2026-12-23 17:16:51 UTC  Verified the strip cancellation on three exact polynomial jets and checked the signed difference-density normalization by direct gamma overlap. Wrote the uniform BV and mollified finite-time error proof.

2026-12-23 17:33:43 UTC  Matched the card URL with the local catalog snapshot, rechecked the submission search and reproduced output.txt from a separate Python process.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001662/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:25+08:00 to 2026-12-24T01:35:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).

## 25 December 2026 · Proof clarification

After the [accepted submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/5766) I reviewed the limitations recorded in the verification report with OpenAI Codex. The proof of (1) now computes the renewal convolution directly and identifies its remainder by positive drift. The lagged term, BV approximation, gamma comparison and smoothing step are explicit. The additional program compares 180-step sums with the analytic envelopes in 168 cases.

Run the original check.py and then [the additional check](check_renewal.py) with Python 3 from this directory. The output files are [the original example](output.txt) and [the added diagnostics](additional_output.txt). Both were rerun and compared against the saved outputs. These checks complement the analytic proof. The hypotheses and conclusions are unchanged. The original research trace is preserved.
