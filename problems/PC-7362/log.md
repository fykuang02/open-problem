# PC-7362 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary is not a full session trajectory.

Read the domain counterexample and the marked transfer proof. I replaced pairwise contour comparison by an adaptive exploration from all changing vertices of the largest graph. Exact enumeration checks that the smaller marginal remains correct despite the random order and that the interior kernels agree.

I use the upper random collar convergence of #10502 as an input, without independently certifying its contour selection. Exact matching requires the same mesh, placement and drawing rule. General rooted convergence and boundary wiring are not covered.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 21:23:37 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
