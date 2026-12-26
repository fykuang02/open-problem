# PC-15249 research record

Checked Definition 2.3, Assumption 1, Example 2.5 and Theorem 2.6 in the Fan–Yang–Yin preprint. Two obstacles to using the ready-made example are the shortest-distance convention and the cusp at zero. The geometric-mixture formula avoids differentiating a truncated profile as if it were periodic and smooth. The missing mass competes with the small denominator, which forced a second comparison at the same t near the finite-size crossing. Exact zeta sums in the script supply the omitted tail. Direct inversion is checked at small N and the normalized envelopes are inspected across size scales. The argument resolves the lower-bound input only.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
