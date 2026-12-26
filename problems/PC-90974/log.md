# PC-90974 research log

2026-12-27. Studied [the proposed analytic reduction](https://github.com/DelicateNorman/fermion-backflow-windows/blob/05bff28c2ba10e2e6de1613e7a493f93a86bbad1/proof.tex) and compared the two-particle tensor estimate. Splitting each orbital exposes a reduced operator of trace two. Using its leading vector to rotate the trial orbitals improves the equal-weight bound. Refining the factors and averaging half exchanges improves the initial four-factor projection further. The same reduced operators are retained under every refinement. I checked the parity constraint on the number of slots, the exact sign-space formula and invariance of the reduced sum under complex rotations. The code also tests the mixed and repeated-orbital inequalities, then uses rational endpoints. There is no finite-degree assumption in the proof.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
