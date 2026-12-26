# PC-8772 research record

2026-12-26. Checked [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008772/), [Chatterjee and Dey](https://arxiv.org/pdf/0911.5702), [Damron et al.](https://arxiv.org/pdf/1810.08270), [the 2026 planar paper](https://hexagonmath.org/pdf/2612.02098v1) and the [project statement of the landscape result](https://github.com/scottnarmstrong/FPP-fluctuations#the-main-result). Found no earlier same-question submission. The project reports kernel checks and explicitly flags the work as unrefereed. I rely on the stated mathematical inputs, with no independent audit of the entire formalization.

Derived transverse confinement by extending a path horizontally at its first high-row hit. Dyadic connections from a wall then control fixed endpoints at the natural width scale. Used the limiting field and positive association to force a slow free crossing. The independent conditional projections of these crossings give the variance lower bound needed for a block CLT.

The [test](check.py) enumerates all 262144 configurations of a small pair of slabs. It compares unrestricted backtracking on the finite graph with the deterministic bounds and computes conditional projections by full enumeration. The [output](check_output.txt) is a check of the decomposition only. The conclusion is limited to dimension two under the listed planar inputs.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
