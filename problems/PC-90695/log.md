# Research record for PC-90695

Compared the deterministic and path estimates in #5989 with the earlier worst-field bound. A uniform charge for every pair with one angle beyond the cutoff loses contraction near the target. Lifting around the field instead gives an error continuous at the cutoff and a separate antipodal term. Verified the resulting one-dimensional bound with a rational mesh.

Executed `python -I -B check.py`. The rational upper sums check the one-angle bound, Gaussian normalizer, monotonicity in inverse temperature and strict path contraction.

~~~text
intervals 797
upper bound for 5c 43947135929/46000000000 rounded 0.9553725
~~~

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:11 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
