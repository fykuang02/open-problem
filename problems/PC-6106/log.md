# PC-6106 verification record

Compared the stacked-slider model and the published collective-coordinate work. I retained both vertical representatives near the edge of the row Brillouin zone and used the actual offset-dependent horizontal phase. The check sums all allowed positive vertical harmonics at three sizes and tests the alias coefficient without numerical differentiation.

Checked the official problem page, the project status and contribution snapshots, and an all-state GitHub search for PC-6106. No earlier exact-number submission was found at preparation. This record summarizes research and validation. There is no supplied checking program. Run `python -I -B -X utf8 check.py` and compare with [the output](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
