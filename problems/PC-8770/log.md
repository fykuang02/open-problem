# PC-8770 research record

2026-12-26. Checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008770/), [the FPP survey](https://arxiv.org/pdf/1511.03262#page=71) and [Feng's one-arm preprint](https://arxiv.org/pdf/2612.24674#page=2). No same-question submission was identified. The new quantitative ingredient used from the literature is the polynomial upper bound in Theorem 1.

Derived a two-arm estimate on an intermediate surface, then tuned the sequence of radii with a common parameter to obtain simultaneous control for all outer radii. Checked the sign of the known reciprocal bound in dimension three. The method leaves a gap between double and single logarithmic growth.

The [test](check.py) enumerates edge masks and compares the disjoint path witnesses with shortest paths on a tube in the cubic lattice. It also tests the logarithmic radius bound for an exactly integral recurrence. The [output](check_output.txt) makes no estimate of a critical exponent.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
