# PC-90511 · Research summary

2026-12-31, China Standard Time. AI-assisted work summary. The full session trajectory is not included.

16:43–16:53. Read the scaled probe estimate, face-counting correction and circular construction of #4448. Replaced the circular support by the exact finite polygon and maximized the diagonal shift subject to retaining its axial endpoints. Tested representative radii including cases where this loses to the previous face estimate. The check uses exact polygon operations and does not enumerate the Hamiltonians.

Run `python -B check.py` in this folder. See [the output](check_output.txt). The analytical argument requires separate review.
