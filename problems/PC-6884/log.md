# PC-6884 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Read the signed crossing and temperature comparisons and checked the published FK scaling estimates. Global Chebyshev alone gives weak tails. I switched to a common grid of buffered blocks, conditioning on spin cuts before using the median and nested interval rule. The finite check tests the interval rule and the binomial bound.

Assumes the arbitrary-pin bound of #10473 and, for the minimax lower bound, Feng’s specific-heat estimate. Reference calibration may be computationally expensive.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 23:17:44 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
