# PC-91072 verification record

I read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091072/), [proposal #9480](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480) and its [proof](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md). I compared the strict-moment theorem, rare-jump obstruction and solvable examples with the present hypotheses. I checked the motivating [vanishing-drift preprint](https://arxiv.org/abs/2612.30979), the [centered harmonic-function theorem](https://arxiv.org/pdf/2112.10244) and the [cone kernel formula](https://www.math.purdue.edu/~banuelos/Papers/cones.pdf).

The proof retains the proposal's moving normalization and two-block estimates. I identified two places where strict higher moments enter. A split at the square root of the block length controls the weighted contribution of an arbitrary exceptional set. At the endpoint the offset recursion may grow, so I chose the geometric block factor only after fixing the comparison exponent and the growth multiplier. I checked these constants for dependence on the block factor. The power saving fails at p=2.

Run `python -I -B -X utf8 check.py`. Exact fractions verify the covariance and moving fourth-moment tail in 80 rows plus the central law, and the exponent balances for five test exponents. See check_output.txt. In the example the centered law assigns positive mass to axial unit steps and holds, so its killed walk is irreducible in the wedge. The analytical estimates address the infinite-time and angular limits.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
