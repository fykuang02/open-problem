# PC-8159 research record

2026-12-26. Reviewed [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008159/), [the product hierarchy](https://arxiv.org/pdf/math-ph/0612075), [the hard-sphere improvement](https://arxiv.org/pdf/0705.1658) and [the continuum tree recursion](https://arxiv.org/pdf/2109.01094). No same-question submission was identified. The products and the use of exclusion regions are established ideas.

I derived a negative-activity continuation test with a radius-dependent cap, checked it first on a numerical grid, then replaced the search and all final comparisons with integer and rational bounds. The [program](check.py) rebuilds the certificate and the [output](check_output.txt) gives the positive margins. These are sufficient lower-density constructions. They do not determine feasibility at the terminal intensity.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
