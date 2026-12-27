# PC-15749 research log

2026-12-27. Read the strip expansion and dephasing setup in Kumar et al. Rewrote the boundary response in terms of posterior phase-bit correlations, then bounded the temporal excess entropy through the chain state at a cut. Tested the orbit average and conditional bit formula by exhaustive finite summation. No new numerical critical exponent is claimed.

Checked the Physics Commons status table, current problem page, contribution list and all-state GitHub search by problem number. The cited sources were used for context or explicit inputs as specified. This record summarizes the work. A full redacted AI trajectory is not attached. Run `python -I -B -X utf8 check.py` in this folder to reproduce the [output](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
