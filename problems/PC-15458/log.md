# PC-15458 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Read the planar matching and two ordering estimates in #14453. Isolated the dependence on an unselected middle block. Assigned a parity to minimize double requests and integrated all other turns conditionally. Combined the two separate comparisons only after estimating their costs. The enumeration verifies the request bound on paths through eleven vertices. The enumeration caught the odd-k endpoint loss of one extra half unit. It is included in the bound on the number of interior representatives.

The input lemmas of the recent submission #14453 have not been independently re-established here. This estimate is still superpolynomial and neither proves nor refutes the predicted exponent or amplitude.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:27 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
