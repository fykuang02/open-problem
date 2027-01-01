# PC-91664 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Compared the benchmark numerators in #16779 with the two regimes of #17212. Grouped walks by vertical jump count and unfolded the row sequence using weak bridges. Checked both box comparisons including zero stretches and a potentially empty prefix. Integrated strict endpoint orders exactly and checked every displayed low-weight cell. This uses no numerical extrapolation of a derivative.

I rely on the span-two formula in #16779 for the evaluated lower endpoints. I do not improve its four benchmark pairs, execute the width-400 construction of #17212, or give evaluated endpoints over the whole interval.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:27 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
