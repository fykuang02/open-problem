# PC-14343 research log

2026-12-27. I checked the integrable and Poisson limit literature and the different three-window proposal #9403. Sampling without replacement isolates the effect of revisiting boundary cells. Counting last occurrences gives an invariant-component rate even with repeated positions. A chord calculation then eliminates the unspecified grid scale in annuli. The quadrature uses SciPy.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
