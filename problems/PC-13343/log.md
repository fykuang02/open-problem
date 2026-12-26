# PC-13343 research log

2026-12-26. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013343/), [two-channel derivation](https://arxiv.org/pdf/1807.09992) and [companion Letter](https://arxiv.org/pdf/1807.09948). Their fixed-count asymptotic suggests a pairwise logarithmic cost. The tracker search found no earlier same-card solution.

I converted the radial cutoff form to a half-line form with a molecular boundary weight. A logarithmic trial cutoff and its dual spectral bound give the same leading coefficient. To keep the sufficient interval useful as the number grows I then cut only the new pairs when adding one particle and restored boson symmetry through the square root of the averaged density.

I checked the constants, spectral normalization and resolvent comparisons in [the code](check.py) and recorded [the output](check_output.txt). The argument covers an explicit neighborhood of unitarity and leaves the interior of the full interval unresolved.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
