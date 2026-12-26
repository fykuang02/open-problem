# PC-15306 research log

2026-12-26. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015306/) and [sphere study](https://arxiv.org/pdf/1703.07095). The distinction between positive energy at shift seven and zero-mode searches on another sequence motivated two separate calculations. The tracker search found no earlier solution of this card.

I first converted the pair projector into a rational differential operator. A single determinant need not overlap the target, so I used an algebraic seed of provably high enough degree. The finite formula still solves a large scalar polynomial. I included a second, absolutely convergent coordinate expression with no spectral input.

I then tested the relative-three condition against the independent centered symmetric polynomials of a triple. The spherical curvature changes the derivative coefficient, which matters to the no-zero proof. I used exact arithmetic in [check.py](check.py), verified the quotient identity and checked the first two energies in [the output](check_output.txt). Neither the absence of zero modes nor the construction gives a thermodynamic gap.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
