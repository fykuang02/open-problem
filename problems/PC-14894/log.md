# PC-14894 research record

2026-12-26. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014894/) and the discussion in [Nerattini, Brauchart and Kiessling](https://arxiv.org/pdf/1307.2834). The reported [eleven-point](https://arxiv.org/abs/2612.10505) and [thirteen-point](https://hexagonmath.org/pdf/2612.01219v3) Coulomb results give a separate route to the sign. I did not verify their complete computer-assisted arguments and do not use their optima. I found no prior same-number contribution in the supplied search.

A conventional degree-ten linear bound left a small gap in the wrong direction. I split rows by the number of points above a dot-product threshold, distributed the harmonic norm across rows and searched for a common coefficient vector with two sets of affine corrections. A discretized linear program with tangent bounds on the quadratic cost was used only to find candidates. Rounding the coefficients and lowering the offsets allowed a short exact proof by Bernstein subdivision. The [verifier](check.py) checks all polynomial inequalities, integer scores and explicit fractional counterexamples to the relaxation. See its [output](check_output.txt) and the [proof](README.md). This establishes one local arithmetic constraint, without a general classification.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
