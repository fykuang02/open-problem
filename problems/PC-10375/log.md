# PC-10375 research log

2026-12-27. Compared the motivating comb and synthetic-band papers with the finite Kerr model of Mittal et al. The checkerboard transfer can lose rank at equal hopping. Kept the global energy test independent of this condition. Derived the local continuous-spectrum test by stationary conditional replication and propagation of variations, and checked an actual rank failure, power cancellation and the tangent Gramian in a small example. No inference of a positive Lyapunov exponent or a chimera from these calculations.

Checked the Physics Commons status table, current problem page, contribution list and all-state GitHub search by problem number. The cited sources were used for context or explicit inputs as specified. This record summarizes the work. A full redacted AI trajectory is not attached. Run `python -I -B -X utf8 check.py` in this folder to reproduce the [output](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
