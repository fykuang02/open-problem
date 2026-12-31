# PC-8528 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. Redacted research summary only, without a full trajectory.

Compared the six-shift estimate and the parity count of #5484 with an automaton rejecting short returns. Tested several cutoffs, then used length 14 and index 16. A trial at n=20000, x=3 did not certify contraction in the search budget. The final integer check certifies nine rows and records the iteration counts.

I use the shift and run lemmas of #5484. This improves a sufficient condition only, leaving the general n>2 problem open.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 23:17:45 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
