# PC-4076 research log

2026-12-26. Read the phase-source and fugacity-relaxation papers. Isolated the fixed-energy number mode before reducing the dispersion, then used resolvents to avoid imposing a spectral gap on typical phonons. Distinguished a lower bound, a scaled-time limit and a dual-norm test for the long-time limit. A unit check restored the factor 1/c² when expressing the fixed-wavevector derivative in thermal variables. Numerical tests use a nonunit sound speed, integrate the moments and check the bounds in a three-mode model, without simulating an eigenstate.

The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
