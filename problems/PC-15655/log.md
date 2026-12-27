# PC-15655 research record

27 December 2026. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015655/), its status, the contributions index and all-state GitHub issue search by number. I compared the real edge question to arXiv:2505.11993 and the Gaussian comparison method in arXiv:1502.05003. I retained the affinity deficit of the three-block smoothing operator and handled negative overlaps separately. The audit checked the doubled diagonal comparison, the lower spectral bound for the adjacency matrix, the periodic difference estimate and the distinction between a lower and upper localization length. A finite test independently verifies both algebraic inequalities.

The record summarizes the work and its checks. It does not contain a full session trace.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
