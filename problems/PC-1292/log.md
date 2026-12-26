# PC-1292 research log

2026-12-26. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001292/) and the [original questions about many-hole sectors](https://arxiv.org/pdf/1404.3220). The tracker returned an unrelated issue-number match. No same-problem result was found there.

I separated the static spherical endpoint from the mobile problem. [Gebert](https://arxiv.org/pdf/1503.03654) gives the bare overlap. [Otte](https://arxiv.org/abs/2207.11029) and [Gebert and Küttler](https://arxiv.org/abs/2609.00255) analyze Hilbert determinants. Here I estimated the actual leakage block, derived the local tilted probabilities and tested momentum-pair factorization via Cauchy minors. The distinction between the finite generating parameter and the bare endpoint survives at leading logarithmic order.

[The calculation](check.py) uses both signs of the scattering length and includes the bound column. The first variance tolerance of 0.003 was too tight for the positive-scattering-length sequence. The [recorded slopes](check_output.txt) show its remaining deviation explicitly. I checked a separate minor identity rather than fitting the many-pair exponent. Recoil and the order of limits require separate analysis.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
