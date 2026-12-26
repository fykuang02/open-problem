# PC-13377 research log

2026-12-27. I checked the unit-star and family issues in #7659. I compared two FK representations, used the good-box estimate and the wired/free edge bound, and checked the finite-torus homology factor separately. The thick-tube conclusion requires localizing the whole conditional distribution, since a bound for each fixed Fourier mode would not establish uniformity.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
