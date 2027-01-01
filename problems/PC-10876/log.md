# PC-10876 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Compared #3676 and our #15080 to the speed proof of #14441 read for the previous batch. Checked its unused coordinates, diagonal maps and atom recursion. Adapted #14449 by choosing a cheaper intermediate dispersion scale before the last connector stage. The script tests the maps on all four-dimensional steps and checks the powers in the cost estimates. The speed recursion itself is an external input.

I use the speed recursion from #14441 with dimension checks. This leaves ν(4), logarithmic swelling and the lower-dimensional conjectures unresolved.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:13 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
