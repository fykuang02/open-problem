# PC-91474 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Reused the existing short-interval propagation estimate and positive forward moment measure. Traced the loss from ignoring the reflected sum. Derived a signed Laplace representation, split the reflected frequencies at a quadratic cutoff in test degree, and compared the tail exponent with the coefficient norm. The program checks partial fractions and test polynomials on finite examples.

This is a partial result. I use the one-sided interpolation estimate of #15723, and neither obtain the conjectured n maxima nor an efficient numerical value of K.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 22:18:16 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
