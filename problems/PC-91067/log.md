# PC-91067 research record

The [official page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091067/) calls for expert review. The same-number search returned [proposal #9456](https://github.com/OpenRSI-Foundation/physics-commons/issues/9456). I read the lower-bound argument and example scope in its [fixed note](https://github.com/DelicateNorman/hidden-sphere-wave/blob/430e4f787d2e1947d93aa5f9c3b129baf73e146b/proof.md). The two-triangle obstruction for two sites, primitive inequality count and parity observation originate there. Literature checks included [Klatt et al.](https://arxiv.org/abs/2612.32237) and [Connelly et al.](https://arxiv.org/abs/1301.0664).

Counting alone allows many high-population contact graphs. The [new deduction](README.md) uses a velocity jump repeated at just one interface per period, with its secular part handled as strain. This forces all interfaces to span, eliminates square stacking by a hidden translation and allows propagation of the triangular wave obstruction through an arbitrary number of layers. Projecting along a single unit translation gives a separate edge bound.

Run `python -I -B -X utf8 check.py` with the standard library. The [exact-rational check](check.py) samples five rhombic unit bases and enumerates empty circles in a finite neighborhood. [Output](check_output.txt) distinguishes four contacts in the square case and triples otherwise. It tests geometric formulas only. No universal lower bound beyond three, smaller realization or full survey of lattices is claimed. This technical record excludes full session traces.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
