# PC-90943 research log

2026-12-26. Read the new stationary chain question and Barford's distinct initial-state convention. Trying to bound reciprocal overlaps edge by edge leaves uncontrolled near-nodes. The diagonal representation of a test vector commutes with the Jacobi Hamiltonian. Summing just its first off-diagonal commutator cancels the second neighbors and supplies the boundary test. Used a finite-time resolvent to avoid the finite-size saturation problem.

Checked the change of variables for the center estimates, including which end of the chain supplies the Jacobian, and used only Gaussian Fourier contraction and spectral tails. The scalar slope envelope follows from positive spectral mixtures. Ran python -B -I -X utf8 check.py on three open chains and four endpoint ratios. No matching prior solution appeared in the checks. These facts do not constitute an evaluation of the proposed small-u limit.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
