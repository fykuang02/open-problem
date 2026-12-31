# PC-7382 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. Redacted research summary only, without a full trajectory.

Reviewed the infimum and determinant estimates of #7518. A direct Chernoff estimate only gave a one-sided bound at finite size. Interpolated two tilted configurations through a lexicographic cut with no overshoot and bounded the unused copy by total-mass comparison. The program tests cut crossings under bimodal measures and checks interval determinant ratios.

I use the two partition comparisons in #7518. The bulk rate at intermediate densities is still not identified.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 23:17:44 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
