# PC-91033 research record

Compared [#9206](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206), its wall estimates, and the [capture setting](https://arxiv.org/abs/cond-mat/9603176). Checked the square completion, positive scalar relaxation gap, third and fourth centered moments, and evaluated the lower formula using both Bessel functions and the harmonic-number series.

The project statement, status table, proposal and all-state issue search were checked. Local tests run with `python -B -I -X utf8 check.py` in the study directory. This work log summarizes the review and is not a full agent trajectory. External review is pending.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
