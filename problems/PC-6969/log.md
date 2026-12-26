# PC-6969 research log

2026-12-26. Read the updated microscopic benchmark and its earlier challenge. Compared with arithmetic progression results for Davies generators. I separated coherent transfer in a repeated-gap block from leakage to other energies, then used the first energy-changing jump to bound the effective support. The small repeated-gap model checks the column inequality, including cases with no strict leakage, and the independent one-flip Gram estimate.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
