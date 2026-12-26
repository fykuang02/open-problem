# PC-8778 research log

2026-12-26. Compared Fock-space and susceptibility diagnostics and chose a twist for which the free reference levels are simple on prime rings. Summed from fixed pair-momentum and relative-angle offsets before averaging over occupations. Kept the first-order diagonal shift in the resonance test. Checked real-space pair determinants and the complete two-index sums with python -B -I -X utf8 check.py. These diagnostics do not prove a level-statistics or ETH transition.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
