# PC-90948 research log

2026-12-26. Read the original model and the strong-coupling construction of Zhang and Cui (#9012). A correlated single-height gradient ansatz suggested only a small gain. Testing binary heights instead exposed a degeneracy of alternating intervals. I counted both endpoint costs, kept the block size fixed during the strong-coupling limit and checked every move in blocks of lengths 3 through 9 by exact arithmetic. The independent check compares the word enumeration to the geometric sum.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
