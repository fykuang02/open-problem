# PC-90878 research log

2026-12-26. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090878/), [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/7225), [prior proof by Haoyu Sun](https://github.com/DavetheSlayer/physics-commons-solutions/blob/0b316d4faa5c7a158d19a94d7e854ffc771f4dfc/pc-90878/proof.md), [competition review](https://arxiv.org/abs/2408.03112) and [disordered-pair study](https://arxiv.org/abs/2511.19389). The prior work gives a spectral representation and lower bounds for the observable. I pursued the complementary loss from the free-spin value.

The torque commutator converts a filtered spectral integral into a lower estimate on the loss. To justify using clean sea data at shrinking frequency width, I controlled deterministic fermion probes in operator norm after disorder averaging and used an energy separation in the thermal operator space. This keeps the volume limit first.

[Checks](check.py) test torque matrix elements, a thermal inequality and the logarithmic integral. [The recorded numbers](check_output.txt) have no bearing on the unresolved zero-frequency fraction beyond those checks.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
