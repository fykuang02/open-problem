# PC-14844 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This is a redacted summary, not a session transcript.

Checked #8230, the zero-field result #10470, the joint premise of #10473 and the overlap and posterior arguments in #10474. Compared with the polynomial-chaos and continuum random-field literature cited in the note. Changed variables to bounded tanh fields before taking moments, then separated the drift, Gaussian replacement and high-degree bounds. The script checks the factorization on asymmetric two-point variables and the exponent balance.

The pure thermal convergence and moment estimates are assumptions from those manuscripts. This does not cover other hosts under disorder or uncentered fields with diverging rescaled drift.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 22:18:15 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
