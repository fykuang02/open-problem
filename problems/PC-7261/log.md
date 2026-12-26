# PC-7261 research record

2026-12-27. I checked the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007261/), [Lewin, Lieb and Seiringer, §3.2](https://arxiv.org/pdf/1903.04046#page=10), the [slab reduction](https://arxiv.org/abs/2102.12987) and [periodic gradient expansion](https://arxiv.org/abs/2612.07447). The same-number search returned no earlier contribution.

The exact one-dimensional prescription separates the transverse momenta. The ideal channel amplitudes have a singular derivative at their moving endpoints. I balanced a regularization of that derivative against the constrained kinetic excess. To distinguish an artifact of the regularization from a limitation of the prescription, I allowed every longitudinal population profile on a sloping test region and obtained the same error scale from a one-dimensional Poincaré estimate. The general upper bound pays for the envelope and the lower bound is restricted to this trial class.

The [test](check.py) uses mpmath quadrature in both dimensions to compare the direct and factored energy excess, its scaling, the dilation cost and a Poincaré constant. See [output](check_output.txt) and [derivation](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
