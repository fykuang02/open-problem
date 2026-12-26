# PC-11158 research log

2026-12-27. I separated the generic-gap issue from the single-axis escape estimate, compared the older complete-channel bound, then replaced a second moment cutoff by nested commutators to retain a power of the perturbation scale. The numerical check uses NumPy.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
