# PC-2339 research log

2026-12-26. Checked the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002339/), the [lattice AFMC study](https://arxiv.org/pdf/2408.16676) and the [imbalanced virial convention](https://arxiv.org/abs/1008.1457). Tracker hits involving the number 2339 concerned other problems.

I retained center-of-mass dependence through the radial level count and Gaussian integration. The mixed pair drops out of the direct spin derivative, so the activity must be eliminated separately in the two gases. I cross-checked the answer with fixed-number spin multiplicities and derived an independent covariance path for finite lattices.

[The code](check.py) compares both integral reductions, enumerates the spin sums and checks the retuned derivative on a toy spectrum. [The output](check_output.txt) is a high-temperature benchmark. The transition-region extrapolation remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
