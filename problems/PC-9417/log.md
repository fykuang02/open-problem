# PC-9417 research log

2026-12-26. Compared the GHD and long-range kinetic settings with the exclusion map and the lattice cosine collision shell. Focused on a hard exclusion gas where all the particle ranks are finite after compilation of the short-range perturbation. Derived the spectator terms before squaring. Used Pauli antisymmetry and reversed transitions to control the Jacobian at degeneracies. Tested the explicit rate by adaptive integration and an independent momentum grid. Ran python -B -I -X utf8 check.py.

The limit of the second-order coefficient does not by itself justify the kinetic scaling limit. The associated nonzero three-body vertex removes modes protected by the two-particle shell.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
