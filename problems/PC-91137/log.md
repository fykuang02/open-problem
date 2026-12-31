# Research summary

Compared the exact centering conventions in #10034, #10628 and #10645. Used the smoothed avoidance operator to retain a uniform error near time zero. Isolated the harmonic sum in the return operator. The check sums the spectrum until the dimensionless eigenvalue exceeds 60 and compares the residual finite part with 2 EulerGamma minus one.

Reproduction command in this directory is `python check.py`. See [recorded output](check_output.txt) for the numerical results. The calculation is a consistency check. The argument is in [the note](README.md).
