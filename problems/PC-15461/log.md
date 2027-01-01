# PC-15461 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Compared the random-scale and one-window statements of #14441. Replaced sliding half-energy calculations by conditional expectations on dyadic cells, used monotone energy extraction and an enlarged cell to recover sliding windows. Tested the exact finite identities on nonaligned piecewise-linear scalar paths. No random-walk limit is inferred from that check.

This depends on estimates in #14441. It does not rule out zero slopes everywhere, exclude exceptional exponents, or determine a nondegenerate scale or the full walk law.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:27 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
