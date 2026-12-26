# PC-90944 research log

2026-12-26. Compared the stationarity and truncation quantifiers with Yu, Rudner and Trivedi. Absolute pointwise bounds on a string of free fields would give a poor time exponent. Kept the actual times of explicit insertions and summed partial Wick pairings after restoring the unitary segments. Iterating one commutator at a time distinguishes the response from the covariance.

A hard spatial cutoff of a covariance can destroy positivity. Used a temporary Gaussian frequency filter plus diagonal spectral padding by the removed row mass. The contour constants use time integrals, so the smoothing can be removed after the finite-volume comparison. Dyadic volumes then lead to a polynomial exponent. Ran python -B -I -X utf8 check.py. No same-number prior result was found. The finite-power spatial response case remains open at exponent one.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
