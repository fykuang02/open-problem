# PC-90953 research log

2026-12-26. Read the original ABP formulation and the regularized convergence paper arXiv:2501.17979. Passing the full force-density product to a weak limit would require extra compactness. I used two projected momentum balances instead, then a short free comparison interval for the entropy. The remaining input is bounded marginal Fisher information along selected windows. The diagnostic checks the Gaussian covariance and the signs of the two force balances, not convergence of an evolving PDE.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
