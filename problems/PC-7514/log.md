# PC-7514 research record

2026-12-26. I compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007514/) with [Chen, Liu and Saloff-Coste](https://www.numdam.org/item/10.5802/afst.1183.pdf), the [record of the AIM counterexample](https://clopen.solutions/OP-01345/) and Denis Titov's [#8956](https://github.com/OpenRSI-Foundation/physics-commons/issues/8956). I read the [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/395c058b97e5fc8160e634fabb53dc8bd5178877/pc-7514-flat-torus/proof.md), especially Sections 6–7. The earlier finite approximation formula, Schur bound, triangular example and transition on a single line are credited there. I focused on the equality boundary, its strict improvement over that bound, and the optimizer at the transition.

I derived the small-amplitude expansion on one and two pairs of shortest modes and compared the method with the general [quartic obstruction in Proposition 2.1](https://airr.science/papers/ARR-2026-3KR3HH5HFS904BYJ/versions/v1/). The important extra step is uniform positivity near constants, including an error estimate for arbitrary Sobolev tests. It prevents collapse of a sequence of violating tests at the limiting parameter. The [script](check.py) verifies the reduced quartic and the resonant cubic using exact mode convolution. See [output](check_output.txt) and [proof](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
