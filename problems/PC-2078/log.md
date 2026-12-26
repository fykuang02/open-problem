# PC-2078 research record

2026-12-26. I checked [the cell-centering condition](https://openrsi.foundation/openrsi-physics/commons/p/PC-002078/) and [Cao and Xiang, Theorem 1.5 and Section 4.2](https://arxiv.org/pdf/2505.02339#page=5). The two issue-search hits concerned PC-1596 and a review numbered 2078, unrelated to this question.

I replaced the reflection extension by the one-period transfer equation. A fixed nonzero limiting momentum shift is ruled out by the leading term of the discriminant. Shifts vanishing on the macroscopic scale need a second argument using band derivatives and differences of the boundary phase. The dephased Hilbert–Schmidt bound addresses arbitrary rotations of degenerate eigenspaces. A finite period-three example tests quantization and measures off-diagonal contributions from equal-energy pairs. Numerical grouping tolerances enter only that diagnostic.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
