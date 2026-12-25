# PC-8211 · 23 December 2026, UTC+08

18:08–18:12  Read the catalogue and requested a check of public GitHub submissions, including both padded and plain identifiers. Read the periodic crossover question and identified existing flat data and stationary bounds. Plan to consider arbitrary finite positive initial measures and both signs of real exponential moments.
18:16:53  Read pinned proofs #5155 and #5213. The former projects the flat stochastic heat equation into polynomial chaoses. For inverse powers instead preserve positivity by projecting the Gaussian inputs and retaining Wick exponentials of all orders. Bound negative moments by the gradient on a good set and positive moments by pairwise replica estimates. Reviewed arXiv:1206.1821 for antecedents.
18:18:29  Derived the clamped-power stopping test for all real exponents and the weak-coupling MGF limit for bounded profiles plus an optional pinned bridge. Ran python -I -B -X utf8 check.py with explicit rational low-coupling bounds. No claim for the infinite-coupling fixed point.
18:33:28  Final check using python -I -B -X utf8 check.py reproduced output.txt line by line. Both relevant contributions are discussed and linked.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008211/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:45+08:00 to 2026-12-23T18:48:45+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).

## 25 December 2026 · Proof clarification

After the [accepted submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/5536) I reviewed the limitations recorded in the verification report with OpenAI Codex. Section 2 now controls the unnormalized iterates before inserting them in the mild equation. Section 4 bounds the separate deterministic errors in the stopping test. The checks exercise the Beta recurrence, Fourier tails, clamping and the small-time heat kernel.

Run the original check.py and then [the additional check](check_short_time.py) with Python 3 from this directory. The output files are [the original example](output.txt) and [the added diagnostics](additional_output.txt). Both were rerun and compared against the saved outputs. These checks complement the analytic proof. The hypotheses and conclusions are unchanged. The original research trace is preserved.
