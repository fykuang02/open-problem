# PC-90846 research log

2026-12-26. Read the proposed dispersive fiber model, the materials of #8384 (especially the two-phonon bound and the feedback obstruction), and background on physical trapping rates. A fixed number of emitted phonons gives only a polynomial residual in the preceding argument. Used a cutoff proportional to inverse adiabatic parameter and tested the creation step against the kinetic plus number denominator. Separating equal and unequal inserted indices keeps the direct term at the correct self-energy. The exchange kernel instead admits a uniform Hilbert–Schmidt estimate at fixed spectator momentum.

Checked the zero-mode separation by a one-phonon trial and a codimension-one lower bound, before exponentially weighting the sector equation. A constant logarithmic weight gives a weaker bound. Integrating a variable weight and keeping a fixed small initial interval unweighted gives the coefficient in the manuscript. Ran python -B -I -X utf8 check.py for sectors one through four and the integral. The numerical checks do not estimate the physical survival probability. The upper lifetime and exact action law are open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
