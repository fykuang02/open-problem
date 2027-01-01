# Research record for PC-90682

Inspected the static move accounting, diagonal table and local window argument of #6827. The rounded bulk number is used only at deficient sites in the diagonal difference. For thermal estimates an extensive spin entropy error would overwhelm a surface cost. Keeping the weighted static spin operator until after the trace preserves the exact full spin pressure away from mixed windows. Checked the previously printed decimal lower endpoint conservatively and enumerated periodic mask boundaries.

Executed `python -I -B check.py`. The exact tests check the threshold arithmetic and window union counts, then enumerate all 65,536 masks on a four-square torus to test parity, multiplicity and row perimeters. They do not recheck the earlier large certificates.

~~~text
bulk lower bound 186812776613/160000000000 perimeter cost at lower endpoint 1624997/7500000000000
window union sizes 30 28
dual edge sets 32768 masks per set 2
~~~

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:11 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
