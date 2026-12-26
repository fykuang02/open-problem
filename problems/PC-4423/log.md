# PC-4423 · Local research record

The numerical sign issue in discussion 7715 prompted an independent construction starting from the positive vacuum projector. The coefficient (1−2α)/α agrees with the ratio of two cotangents in the spin-one FZ density at level eight. The condensation identification alone would not determine the seam, so I derived a path transform for periodic and reflected boundary conditions. The sign on the height-one loop and the end phase in the reflected sector are necessary in the given gauge.

I verified the entire local table for every allowed two-step path and checked the alternative expression using an independent quantum Racah sum. The periodic tests use lengths 3 through 6 and compare the full intertwining matrices including both endpoint parities. Translation intertwining and the bulk equation imply the seam equation. The checkerboard inequality for the negative sign uses positive spatial kernels in the displayed gauge. This check tests positivity on all necessary subspaces and leaves the strictness of the ground-state difference open.

The longer-ring calculation acts directly on the tensor product as matrices, applying the two ordinary Fibonacci projectors from opposite sides. The sparse solver uses a fixed seed, and the residual of every reported Ritz vector is tested. The length-12 product dimension is 103,684. At the shorter lengths the solver search space was enlarged after a narrower search missed members of near-degenerate groups. Residual checks do not certify completeness, so level ratios are numerical evidence. In particular at lengths 6 and 10 only the isolated very small positive-sign gap is used in the discussion. No numerical estimate at these lengths enters the positive-sign continuum comparison.

All primary formulae and physical inputs are linked in the manuscript. The finite lattice results require neither a conformal interpretation nor an inference of equivalence from equal central charges. Sector assignments beyond the exact exchange to reflection map remain a scaling hypothesis.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
