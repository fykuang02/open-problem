# PC-7732 research log

2026-12-26. Read the earlier routed criterion, its transfer example and the interpolation and recovery literature. I replaced separate fidelity errors by one analytic product. Taking a compact phase limit before branch selection avoids a closedness assumption. The doubled transport copy removes the many-particle permutation sign. The test compares the derivative and normalization identities on a four-site state and evaluates the separation bounds.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
