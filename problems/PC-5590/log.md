# PC-5590 research record

2026-12-27. I compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005590/) with [Rosenzweig, §7](https://arxiv.org/pdf/2608.17155), [Di Marino and Lelotte](https://arxiv.org/pdf/2607.11440) and the two-marginal [radial transport formula](https://arxiv.org/pdf/1104.0603). The same-number search returned a citation to an unrelated issue number concerning PC-2256.

I varied the ordered radial quantiles so that the optimal pairing remains exact throughout the variation. The crucial extra check was to exclude holes before differentiating the inverse mass function. A uniform-ball trial bound makes the inner mass estimate incompatible with a hole or a zero at the center. Matching the center and boundary then gives the fractional correction. Initial-value uniqueness only applies at a fixed normalized median value.

The [test](check.py) checks transport derivatives by quadrature and finite differences, the gap bound by rational arithmetic, and the inverse power law on a known profile. See [output](check_output.txt) and [proof](README.md). No computation asserts radiality or uniqueness of the free scalar.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
