# PC-90801 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary omits session details and is not a full trajectory.

Compared the complete grid in #7381, including the unresolved small boundary shifts, with the exact infinite-temperature identity. Reduced the observable to two centered spin bilinears. Kept the finite-population covariance in the first denominator derivative. At half filling the quadratic and cubic differences cancel, so I enumerated all relevant quartic words. The code checks the signs by rational arithmetic and a conservative tail bound.

At 07:17:07 (UTC+8) ran `python -B -X utf8 check.py`. The [recorded output](check_output.txt) concerns limited checks. This is an archive note. Further crossover inferences depend on the reported numerical signs from #7381.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 23:17:44 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
