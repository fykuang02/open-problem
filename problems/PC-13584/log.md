# PC-13584 research record

2026-12-27. Checked the official page, contribution list and all-state issue search. No earlier same-number issue appeared. Compared the hypotheses and qualitative visits in [Giuliani and Guardia](https://arxiv.org/pdf/2204.10602#page=16) with the two diffusion-time works cited in the argument.

A uniform torque bound alone loses the dependence on leakage. Fixed blocks tied to the visit tolerance would require control that the problem does not give between visits. I used a new pair at each block start and stopped each step before possible large momenta. This led to the reciprocal logarithmic integral in (1).

Ran `python -I -B -X utf8 check.py` with SciPy and NumPy. The largest integrated perturbed distance was 10.558582 across 100 test intervals. The test checks only the forced-pendulum comparison and does not simulate a transfer orbit. There is no supplied checker. This is a work summary without a full trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
