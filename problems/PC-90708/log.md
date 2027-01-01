# Research record for PC-90708

Compared the entropy bounds of #6394 and #12994. A mean bond witness alone cannot exclude a large Schmidt weight. The additional ingredients are a finite negative tilt, reflection of the two-column tiles and a test for period-two bond order. Maximizing the compressed exponential permits arbitrary superpositions without counting the states in the window. Checked the neutral-agreement statement and the signs and coupling hypotheses of the quantum XY correlation inequalities. No external formal proof was rerun.

Executed `python -I -B check.py`. The exact checks cover the dimer witness, the two-bond exponential remainder majorant from its series, and the reflection run argument on binary cycles through length 14.

~~~text
trial minus energy per site 67337/132098
mixed words admitting a longer reflected run 21830
~~~

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:10 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
