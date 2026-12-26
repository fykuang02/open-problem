# PC-10370 research record

2026-12-26. Reviewed [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010370/), [Fey, Levine and Wilson](https://arxiv.org/pdf/1001.3401), [the later open-problem discussion](https://arxiv.org/pdf/2501.17938#page=4), [toppled-site percolation](https://arxiv.org/pdf/2603.29420), [the Boolean influence inequality](https://arxiv.org/abs/1909.12067) and [the general crossing theorem](https://arxiv.org/pdf/2011.04618). No prior same-question submission was identified.

I derived a sharp-threshold estimate for Poisson inputs, including a version permitting a small shift of the witness rectangle. Localizing the first large fired cluster permits application of a scale-uniform crossing theorem, followed by finite-range block percolation. The remaining gap is between the resulting percolation and persistence criteria and the infinite-volume stabilization threshold.

The [checks](check.py) compare legal firing to parallel certificate construction on a small torus and test the quantile bounds. The [output](check_output.txt) gives no numerical claim on the limiting density.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
