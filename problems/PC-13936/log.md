# PC-13936 research log

2026-12-26. Compared the existing quasiparticle curves, separated-end predictions and the pair-constrained action of Horváth and Bertini. Expanded in a fixed linear transform of the conserved root densities so that no nonlinear change of initial variables enters the third derivative. Kept a smooth test function through the characteristic integral to fix the half weight of a box discontinuity.

Ran python -B -I -X utf8 check.py. Perturbed the full nonlinear local flux to test the quadratic vertex separately, integrated along sample rays and checked the impenetrable limit. The separate spatial and current pieces show slower convergence on refinement, so the numerical comparison tests the total, with both pieces printed. The calculation concerns the Taylor coefficients of the stated saddle, subject to its validity and differentiability.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
