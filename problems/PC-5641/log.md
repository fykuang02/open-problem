# PC-5641 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. Redacted research summary only. This is not a full trajectory.

I compared the zero-Kerr transfer formula and the certified nonlinear tests of #9778. A uniform error in the final probability alone cannot imply exact zeros. I tested the reversible midpoint condition in the moving tangent frame and checked that the first-order linear correction has no resonant term. The program checks the exactly soluble limit and the nonlinear midpoint crossing at Kerr strengths 1.8 (bracket check only) and 1.4 with RK4 and bisection. At 1.8 the leading approximation was poor at j=45, so I retained the later bracket where signs separate. The exact proof does not rely on numerical signs.

This is a quantitative extension for the two-stroke nonadiabatic test. I do not prove a statement for overlapping dimers, the softening point, or the earlier fractional and trivial-band examples.

Local artifact timestamps (UTC+8, 2027-01-01)

- 06:05:03 — same-problem issue snapshot available.
- 06:10:11 — working proof saved before final copy edits.
- 06:10:14 — [test output](check_output.txt) recorded from [check.py](check.py).

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 22:18:14 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
