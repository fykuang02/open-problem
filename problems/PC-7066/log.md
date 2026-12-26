# PC-7066 research log

2026-12-26. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007066/), [Local-TQO definition](https://arxiv.org/abs/1109.1588), [commuting result](https://arxiv.org/abs/1106.6026) and [three-dimensional example](https://arxiv.org/abs/2503.02928). No earlier same-card tracker submission was found.

I used physical second spins to absorb reference edge signs after flux resolution. This leaves a fixed family of positive virtual interactions, so the activation probabilities have a uniform upper bound strictly below one half. Selecting two incident edges of each square makes the overlap graph triangular. [Subcritical site percolation](https://arxiv.org/abs/0812.1384) then controls block diameters at every positive temperature. The root decomposition also supplies a lower bound on the weight surviving the parity projections.

[The code](check.py) checks actual noncommutation, sign conjugation, thermal odds and a complete encoding truth table. [The output](check_output.txt) records the results. General flux-moving perturbations remain outside this construction.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
