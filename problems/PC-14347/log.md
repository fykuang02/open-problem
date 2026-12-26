# PC-14347 research log

2026-12-27. I separated the physical time change from the return expansion. The ordered-moment renewal denominator gives the exponent when a first-gap moment controls the pole. An exclusion window in the four-symbol shift produces a mixed logarithmic correction. I checked it by high-precision roots and enumeration, and compared the scope with the fixed-test billiard linear response result.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
