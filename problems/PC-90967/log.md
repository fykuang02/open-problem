# PC-90967 research log

2026-12-27. Compared the proposers' certificates and Qian's diffusion reduction. Direct global monotonicity of the unscaled derivative is unnecessary. Factored the two endpoint zeros differently, controlled two time derivatives, then used a binomial tail instead of extrapolating the expansion. The test contrasts the death and coherence generators and locates sample roots. It supplies no finite-size cutoff for the proof.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
