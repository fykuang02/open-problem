# PC-4417 research log

2026-12-26. Checked arXiv:1303.4290 near Fig. 9 and arXiv:1611.02236 §§6.2–6.3. The energy-set reflection at level six is known. The warning about multiplicity and momentum led to testing a staggered automorphism of the integer path graph. A bare permutation fails on the two-dimensional recoupling blocks. Comparing column signs gives a product of nearest-neighbor phases.

Verified the quantum factorial formula with exact squared magnitudes and real algebraic signs, then checked translation, parity and involution on the periodic paths with python -B -I -X utf8 check.py. Separately checked that an open total charge of 3 needs distinct external labels to close in one step. This gives a bounded energy comparison sufficient for the full staggered-field response, without extrapolating the sector momentum rule. No matching contribution appeared in the issue search.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
