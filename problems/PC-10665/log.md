# PC-10665 research log

2026-12-26. Checked the finite-time literature and the classical-limit scaling abstract. A variance bound alone cannot give a two-sided decision at general tolerances. I used polynomial approximations to the event itself and tested an exactly repeated gap with and without phase cancellation. The code uses a fixed conservative error allowance for the illustration. The convergence proof uses a shrinking allowance.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
