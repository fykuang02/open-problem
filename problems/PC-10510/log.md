# PC-10510 research log

2026-12-26. Read Bandak et al., the regularization preprint and conditional-expectation work. Distinguished the path projection from current-state closure. Used a time-reversal covariance witness, then counted an explicit family of orthogonal transverse products. Checked the scalar low-frequency autocovariance separately. The script tests the shell algebra and regression scaling in an independent two-coordinate model. No numerical turbulent flow is claimed.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
