# PC-14574 research record

2026-12-26. I checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014574/), [Rougerie, Serfaty and Yngvason, Section II B](https://arxiv.org/pdf/1212.1085#page=3) and [the later review](https://arxiv.org/abs/2209.14215). The center-of-mass observation and the proposed location are prior. No same-number submission appeared in the supplied search.

I reduced the positive spectrum to a coincidence plane. The two dangerous negative contributions at high relative degree have combined rank at most the exact nullity. This makes a bound on the next negative terms enough. I used orthonormal tensor coordinates to estimate those terms and unnormalized monomials for an independent exact finite calculation by traces. The saved calculation uses no floating-point spectral comparison. The reduction proves the location at four particles only.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
