# PC-6271 research log

2026-12-26. Read the reported boundary exponents in arXiv:2603.23347 and the protocol on the project page. A cubic expansion would miss near-zero lengths. A pointwise infinite phase expectation alone would also be insufficient after choosing the scale. I used bond-pair convergence, compact-parameter truncation and a vanishing low-mode trace bound to handle the scale and boundary. The script samples the two eigenvalues of the covariance per unit energy density.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
