# PC-1294 research log

2026-12-26. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001294/), [original boost argument](https://arxiv.org/pdf/1404.3220), [dimeron calculations](https://arxiv.org/pdf/1112.4364) and [moving impurity perturbation theory](https://arxiv.org/abs/1307.6326). No earlier same-card solution was found in the checked tracker.

I tried to boost a composite without choosing bath labels. A local sum over all atoms gives a quadratic cost with a fluctuation penalty. The variational momentum floor has low-energy particle-hole contributions, so I retained the lower spectral tail explicitly and used the norm difference of two boosted states. The contact limit is stated with its convergence hypotheses.

I checked the finite-span optimization in two ways on specified synthetic densities in [the code](check.py). [The output](check_output.txt) shows cases on both sides of the sufficient static threshold. These are tests of the algebra. Establishing the static and spectral hypotheses for a physical branch remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
