# PC-91076 research log

2026-12-27. Read #9547 and its threshold expansion and disk argument. Checked work on Wigner negativity under loss and Hardy kernel interpolation. Factored disk zeros as in the proposal, retained the full weighted evaluation Gram matrix, and selected a radial similarity weight. Verified the resulting bin bounds by a one-sided integer and rational calculation. This improves the upper bound without proving the triangular extremum.

Checked the Physics Commons status table, current problem page, contribution list and all-state GitHub search by problem number. The cited sources were used for context or explicit inputs as specified. This record summarizes the work. A full redacted AI trajectory is not attached. Run `python -I -B -X utf8 check.py` in this folder to reproduce the [output](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
