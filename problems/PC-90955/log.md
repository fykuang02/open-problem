# PC-90955 research log

2026-12-26. Read the pinned note on the project card, especially the stride transform, periodic limit and finite test. The new step was to control the excess mass of the full-orbit mask in each connected mirror interval. I retained the dependence on missing mass and checked the identity by exact enumeration on common subdivisions. The limiting transmission formula is used as an input.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
