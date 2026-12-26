# PC-11498 research record

2026-12-26. Checked [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011498/), [the original formulation](https://arxiv.org/pdf/0910.2725#page=15), [one-dimensional explosivity](https://arxiv.org/pdf/2601.03411) and [the driven stationary chain](https://arxiv.org/abs/2609.31843). No earlier same-question submission was identified. The model considered here is conservative.

I adapted a stationary collision calculation from my finite-pile work on PC-11501 to all torus displacements. A coupling controls the local limit. Conserved spatial density allows disintegration, and the sleeper bound converts a one-sided Fatou estimate into the gap bound. I have kept that conditioning separate from full spatial ergodic decomposition.

The [calculation](check.py) checks the correlation at every distance on three small periodic systems and includes the finite-volume subtraction in the variance. The [output](check_output.txt) checks the finite identities. No uniqueness or ergodicity test is inferred from those systems.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
