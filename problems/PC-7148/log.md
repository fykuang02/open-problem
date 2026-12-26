# PC-7148 research record

Compared the atomistic boundary problem with mode relaxation and stochastic-bulk Green–Kubo formulations. Used response dissipation to isolate the orthogonal remainder after subtracting the two boundary current channels. Momentum reversal supplies an admissible extremizer. Cross-checked the boundary Hermite identities, stretch integration by parts and trial signs. The calculated finite-dimensional bounds omit the projection in the denominator, which weakens but preserves them. Stationary response regularity and growth of the optimizing subspace remain open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
