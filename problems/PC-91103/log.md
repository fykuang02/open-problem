# Research summary

Compared the short-window formula in §17 of #9716 with the onset theorem in #10580. A direct next derivative calls for control of the heavy tail of the incident sum. Splitting off one marked edge replaces this derivative by a convergent integral. The check evaluates this integral in log coordinates by adaptive quadrature and compares it with the beta identity for several conductances.

Reproduction command in this directory is `python check.py`. See [recorded output](check_output.txt) for the numerical results. The calculation is a consistency check. The argument is in [the note](README.md).
