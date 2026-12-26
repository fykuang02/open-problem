# PC-15300 research log

2026-12-26. Compared ETH-based thermalization with the unique-witness question. I tested the compressed off-diagonal block construction on unequal phase weights and checked the converse by averaging squared amplitudes using the full spectrum. Singular value transformation and polynomial-cost simulation are used as established primitives. No ETH implication of the extra inputs is claimed.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
