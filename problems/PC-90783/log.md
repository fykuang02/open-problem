# PC-90783 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Compared the single-count and fixed-offset results with a radial scale growing like Q/R. Used the tilted estimate for smooth profiles, checked the dual slope restriction and treated point values at jumps by monotone interpolation. Exact arithmetic tests the joint rate formula, including shared intervals and coincident target counts.

Partial extension contingent on the uniform tilted estimates of #6862. It does not settle the moderate-deviation upper bound at general large beta.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 22:18:15 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
