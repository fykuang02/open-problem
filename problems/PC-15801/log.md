# PC-15801 research log

2026-12-26. Read the ice effective Hamiltonian and six states in arXiv:1107.0761, the numerical transition report in arXiv:1204.1325 and the mean-field phase context in arXiv:1311.1817. No matching submission appeared in the issue search. The existing third-neighbor term is a cost for disagreeing tetrahedral patterns. Counting every nearby flippable hexagon equally loses information, so used the missing direction at each ring vertex to charge exactly six units per active ring.

For the converse estimate used a product of alternating hexagon superpositions on honeycomb layers. Checked that the interlayer wall probability need not be one half, and used the worst-case three quarters. Ran python -B -I -X utf8 check.py for local environments, phases, loop words, spectator signs and variational coefficients. The resulting bracket concerns saturation in the leading projected Hamiltonian. No uniform perturbative remainder or microscopic phase identification has been proved.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
