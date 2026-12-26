# PC-14892 research record

2026-12-27. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014892/), [Bravais result](https://arxiv.org/abs/2610.29732), [three-site preprint](https://arxiv.org/abs/2612.23538), [dimension-reduction background](https://arxiv.org/abs/1607.08716) and [Titov’s sliding-layer comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/399) from a separate Physics Commons problem. The same-number search was empty. Titov fixes the heights and the common square lattice, allowing translations and tilted periods. I focus on the compatible cubic torus and allow individual lattice rotations and variable layer heights there.

A rotation can preserve part of a higher frequency shell, so simply discarding the interaction of differently oriented layers would be incorrect. I embedded the complete shells in the common horizontal frequency grid and used squared distances between phase vectors. The height estimate retains positive curvature of even shells and the exact quadratic contribution from the zero mode.

The [check](check.py) bounds the two convergent sums by rational arithmetic and tests a rational rotation with a nontrivial shared shell. See [output](check_output.txt) and [proof](README.md). No uniqueness assertion outside this stack class is made.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
