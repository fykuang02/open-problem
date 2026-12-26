# PC-8327 research log

2026-12-27. I tested a fluctuating length mechanism using conserved local switches. A density probe loses amplitude, which motivated passing to physical dual parity probes. I checked the determinant against finite spin traces and used the Bessel kernel variance to distinguish the inner window from the exponential exterior. A further check of imaginary-time conjugation and factorization of the split thermal trace gives the same exponent and a modified amplitude. Numerical checks use NumPy and SciPy.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
