# PC-14054 research log

2026-12-26. Compared the generic two-purity update in arXiv:2611.11049 with the physical and spatial ordering arguments in the spin-two manuscript. Using only the physical multiplicity required much higher starting purities. Checked the finite turned gate as a Choi matrix to retain the spin representation at every depth, then used the one-versus-three extremal purity list in both directions.

Ran python -B -I -X utf8 check.py. Five outward-rounded steps enter the one-percent defect square from each of the two specified inputs. The spin-three local positive-gate and commutator calculation checks the complement convention. It provides no verified seed for the many-site chain. No same-number prior solution found in the public checks. The existing spin-two ordering lemma and torus recursion are essential inputs.

Added a two-axis comparison on four sites for spins one through three at finite checkerboard depth. The checks agree within relative tolerance 1e-12.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
