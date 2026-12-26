# PC-90952 research log

2026-12-26. Read the benchmark in issue #8525 and the abstract of arXiv:1812.11577. I tested estimates using one cutoff and then a squared product of past survival probabilities. A hard cutoff lost part of the gain. The final adaptive weight permits a direct integral inequality on the full infinite horizon. The lower enclosure on a 1/5000 relative grid failed to certify the target. Refining to 1/20000 gave a strictly positive minimum lower bound and 107509 verified intervals. Only the final integer run supports the reported constant.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
