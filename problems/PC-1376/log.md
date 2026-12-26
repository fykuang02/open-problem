# PC-1376 research log

2026-12-26. Compared the hard-core quench in arXiv:2403.08858 with the spin-one initial fluxes in the question. Keeping the matrix element fixed exposes an extra perfect matching of first hops. Counted disjoint two-hop configurations, then checked the result by exact signed state propagation through the relevant powers on 4 by 4 and 6 by 6 tori. The logarithmic fourth-order coefficient per even site is 92/3 at the check parameters.

A fixed-volume probability expansion alone cannot establish extensive loss. Used the two time contours and equality of final fluxes to force two visits per used bond, giving an explicit uniform disk for the analytic log. Checked the deletion-ratio bound with python -B -I -X utf8 check.py. No late-time extrapolation or claim of thermalization is made. No matching public solution appeared in the prior checks.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
