# Research log · PC-90796

Read #12848 on binary cuts and compared with the sharper facet implication for PC-646 in #14654. Dropping the interaction between steps loses precisely the term at issue for curvature when the slope vanishes. Telescoping over pairs of nested cuts retains it. Shifting one cut by a constant permits two opposed variations of disjoint boundary fields, so the remainder has a sign. Counting multiplicities gives the inverse-square criterion and the square-symmetry factor.

Reviewed the D01 integer margin in #14654. It bounds an exponential involving twice the log excess. The retained credit includes this factor of two and the mixed-difference factor of four. Separately checked the bound for any branches skipped at zero upper demand.

Ran `python -I -B check.py`. The finite tests use an artificial translation-invariant quartic cost to check the telescoping coefficients and rational bounds for the slack conversion. The previous large numerical certificate is taken as an input.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:13 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
