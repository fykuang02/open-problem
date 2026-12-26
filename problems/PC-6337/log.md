# PC-6337 research log

2026-12-26. Read the problem's definition literally and compared it with work on thermal topological order, the open East constraint and finite-temperature toric-code entanglement. I chose a primitive constrained bath to exclude exact noiseless sectors. The checks cover all proper star sets on a small torus and verify the key reversible coordinate change. Robust storage under unconstrained generic noise is outside this construction.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
