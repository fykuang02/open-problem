# PC-8335 research log

2026-12-26. Compared the source on the initial linearization with later strongly non-Gaussian work. I used the problem's exact jump ordering, derived the invariant momentum check, surveyed a small parameter grid at low cutoff to look for sign changes, and selected three points for higher cutoffs and quadrature refinement. Only the reproducible refined cases are reported as evidence. The analytic initial proxy test isolates reference sensitivity.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

The pilot used N+3 Hermite nodes. Cross-review flagged this as insufficient for the claimed degree. The reported runs use 2N+3 nodes including the invariant-state solve.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
