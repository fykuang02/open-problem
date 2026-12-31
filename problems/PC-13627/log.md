# PC-13627 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary omits session details. It is not a full trajectory.

Read the problem and the proof of Proposition 7.1 of Pei's cut-count preprint. The incoming-edge comparison loses weight even when a corner can join two components. Splitting at cut vertices first made a lexicographic recursion possible. Kept separate witnesses indexed by neighbours and retained the extra exterior partition-function factor. Scanned the scalar inequalities and rechecked the final parameters with exact rational bounds.

The argument relies on the unrefereed cut and transition results cited in #7151. It leaves 3≤q≤141 open, including q=3.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 20:23:57 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
