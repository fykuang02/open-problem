# PC-14081 research log

2026-12-26. Compared the signed transfer, the conjectured threshold and the open complex-pole question with Zhou–Nahum and the full manuscript of #7428. The prior core weight improves on a wall-count estimate. Isolated the first off-geodesic column and used its extra suppression to control the subleading Fourier phase. Verified the singularity signs on each side and kept the coalescence case out of the claim.

The check multiplies by the Haar Gram matrix and separately builds the full short-word transfer and the first-hit decomposition, including negative entries. It checks the bounds at representative dimensions including the threshold. The large-time argument in the note uses analytic inequalities, independent of truncation. Ran python -B -I -X utf8 check.py.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
