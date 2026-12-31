# PC-1378 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary is not a full session trajectory.

Compared the earlier proof and the original proposed leakage bound. The finite-ring checks use a separate translation-orbit integer recurrence and a unitary Taylor remainder. I used the small singular-value tail to control cancellation in the spectral moments and included histories with general endpoints for the phase extension. The second-period extension uses the previous residual bounds for the trial vectors.

I have not independently certified the orbit or input rank-one data from #7968. The bounds do not cover all starting phases.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 21:23:36 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
