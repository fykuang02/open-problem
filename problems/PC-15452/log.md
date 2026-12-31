# PC-15452 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary omits session details. It is not a full trajectory.

Read Qian’s proof and array convention and compared my earlier free-box estimate. I tested the quartic certificate by grouping quadruples under translations on even masks and coordinate permutations. Starting from Qian’s array, I optimized the sum of squared eigenvalue shortfalls using NumPy and SciPy, rounded to eight decimal places and checked every quartet independently of orbit reduction with exact integer arithmetic. The archived check requires no optimizer.

The exact transition remains open. The bound on the absolute value of a disorder average does not bound the average absolute magnetization off the line.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 20:23:58 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
