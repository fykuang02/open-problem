# PC-2085 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T02:28:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002085/) with an all-state GitHub issue search. No earlier accepted solution appeared in the catalogue snapshot for this problem.
- 2027-01-02T02:39:08+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the tail question and the finite-volume fractional-moment criterion, then constructed stationary correctors with the bare multiplier. Expanding the fifth-order contraction showed that the subtracted triple convolution is constant only at zero momentum. I bounded its variation via a second derivative and checked the Wick coefficients on a finite cyclic momentum group.

Elgart studied a renormalized weak-disorder edge for a bounded law in three dimensions. I use square integrability of the massless Green multiplier in d ≥ 5 to construct five stationary Wick correctors for the Gaussian law. The fourth-order subtraction controls an otherwise singular first-chaos term, and the resulting positive comparison verifies the Aizenman et al. finite-volume criterion.

## Verification

- 2027-01-02T02:32:57+08:00 · Study file modification time.
- 2027-01-02T02:42:07+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact rational arithmetic on a finite Fourier group compares the full Wick recursion with the simplified correctors through fifth order, including the residual momentum dependence. This tests algebra only.

**Scope.** This gives a sufficient tail, not the location or existence of a sharp mobility edge. No continuous interval or adjacency of regimes is proved. The construction does not extend here to d = 3,4.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002085/) · [Elgart](https://arxiv.org/abs/0804.3347) · [Aizenman, Schenker, Friedrich and Hundertmark, Theorem 1.1](https://arxiv.org/pdf/math-ph/9910022#page=6) · [Hernández lecture notes](https://arxiv.org/abs/2511.04380)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
