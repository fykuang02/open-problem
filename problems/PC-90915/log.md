# PC-90915 research log

2026-12-26. Rechecked the revised question and issue #7892. Used the listed convention that the unsmeared quantum variance is divergent. Compared the spatial commutator idea also used in my PC-90944 note, now with no-jump contractions, one marked insertion and a low-field spectral cutoff. The estimates needed to control arbitrarily late tails require two applications of the integrated bound. For survival from below I used a stopped classical OU comparison and the donor eigenprojection.

Ran python -B -I -X utf8 check.py to check ordered and nonmonotone graph costs, the weighted absorption factor, a frozen fibre and integrated Matsubara coefficients. These tests do not establish kinetic closure or replace the continuum estimates.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
