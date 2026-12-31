# PC-8774 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted research summary is not a full trajectory.

Read the problem, the stabilization proof in #16036 and the point-target versus graph-law distinction. Tested the two parts of the finite cover count separately. Grouping by the common exit site makes the cost linear in the number of covering ends, since all splits at that exit belong to one rooted tree. Used translations of a single witness to bound losses from an expanding inner obstacle. The finite check tests only deterministic counting.

Depends on the stabilization and linear ray estimates of #16036. Does not decide existence. Different lines may intersect and their limiting directions need not differ.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 22:18:15 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
