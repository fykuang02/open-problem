# PC-15657 research record

2026-12-27. Read the problem, checked accepted results and searched all issue states. No same-number submission was found. I used version 5 of Lai and Yang, especially (1.13) and the auxiliary tori in Section 8. A search index also showed an older, weaker abstract. The version matters for the exponent.

A pointwise probability estimate cannot be summed over an arbitrarily large torus. Taking the imaginary part of the negative reciprocal removes dependence on the diagonal Gaussian. One-site spectral averaging then inserts the small interval length before summing.

Ran `python -I -B -X utf8 check.py` with NumPy. The identities held at four diagonal values and the small-torus transfer difference was 0.127944 against the crude 13.897801 residual bound. This finite check does not estimate the asymptotic probabilities. No supplied checker applies. This record omits the full trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
