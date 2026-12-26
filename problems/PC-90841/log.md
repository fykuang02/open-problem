# PC-90841 research log

2026-12-26. Compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090841/) with [#8438](https://github.com/OpenRSI-Foundation/physics-commons/issues/8438) and its linked proof. Checked the infinite-volume ground-state reference and the interaction classes of arXiv:cond-mat/0502146 and 2004.02174. The issue already treats dimer eigenstate conditions and some energy comparisons.

The distinction between simultaneous cancellation in one covering and energy minimization suggested changing the covering used to build the variational competitor. Rotation gives a second, linearly independent strong-bond direction. An off-center displacement is essential when the central difference vanishes. For the independent coset result I used a three-spin test rather than a two-spin test, to retain a nonvanishing rotationally invariant two-point factor from each coset. A finite convolution kernel would entail an impossible one-site annihilator.

Ran python -B -I -X utf8 check.py. Verified the two singlet eigenvalues by direct projection, and the chirality contraction for both choices of endpoint and both placements of the third spin. No exclusion of general entangled paramagnets follows.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
