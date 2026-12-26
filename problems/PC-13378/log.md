# PC-13378 research log

2026-12-27. I used the published Sweep threshold strategy as a guide, then derived an event bound directly in the noncommuting Gibbs state. I separated longitudinal bias from clearing, and treated high temperature by a two-copy expansion with onsite terms resummed. The exhaustive box test checks the anchor-height argument.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
