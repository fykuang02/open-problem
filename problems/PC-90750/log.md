# PC-90750 research record

2026-12-26. Checked [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5783) and the field, variance normalization and high-dimensional result of [Biskup and Chayes](https://arxiv.org/pdf/math/0207242). Their theorem gives first order in sufficiently high dimension. The issue search identified no earlier same-question submission.

To make a numerical dimension sufficient, retain the entropy conditional on one sublattice in the upper bound. Independently improve each lower trial by sampling one sublattice from its Gibbs conditional. The latter improvement depends on the difference between the trial field and the field of its mean spin. This difference is explicitly allowed for by the 0.94 factor.

Checked the spherical comparison by expanding the Gaussian determinant, the fourth moment by its pair partitions and the infrared error by a five-coordinate estimate at the singularity. Ran the [exact rational certificate](check.py) and retained its [output](check_output.txt). The certificate brackets the trial-line crossing, which need not be the actual transition point. No bound for dimension three follows.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
