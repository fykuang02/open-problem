# PC-14854 research log

2026-12-26. Read the listed problem and Tomar's Lemma 4.9 and Remark 4.12. Direct expansion of the cubic discriminant in six independently shifted root magnitudes gave 126 negative coefficients. Passing to ordered differences made every retained coefficient positive. To extend beyond cubics, separated the two sets of variables in the character basis and multiplied integer coefficient matrices. The resulting scale uses x equal to twice the physical scalar product.

Checked all four degree pairs using python -B -I -X utf8 check.py. Counts and minima are in [check_output.txt](check_output.txt). Recomputed the base point by direct sphere moments and exact root counts to guard against a wrong character normalization or a quartic with two complex pairs. The certificate has no degree-independent sign argument. No matching prior solution appeared in the catalog and public issue searches.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
