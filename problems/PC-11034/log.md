# PC-11034 research record

2026-12-27. I checked [Jecko's threshold question](https://arxiv.org/pdf/1303.5833), the [general two-cluster setting](https://arxiv.org/abs/2304.11904) and the [explicit half-line Coulomb density](https://arxiv.org/pdf/1712.04068), especially (2.26) and (3.28). The same-number search returned no previous contribution.

I took the classical Coulomb factors and hydrogen levels as input. The key checks after summing angular momenta were a trace-class majorant stable under nuclear translations, a common analytic function matching the deleted shell projections, and a lower bound testing the moving cusp on a fixed input. The result is limited to the single-center, single-electron threshold with exponential weights.

The [test](check.py) combines exact rational comparisons for the bound shells with high-precision mpmath calculations for the continuum normalization and the cusp modulus. See [output](check_output.txt) and [proof](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
