# PC-13583 research record

2026-12-27. Read the problem report and the Giuliani–Guardia observation about physical Klein–Gordon springs. The all-state search and contribution check found no same-number solution. Compared the pendulum diffusion and Klein–Gordon Fourier cascade works linked in the proof. I used the arXiv numbering of the Gidea–de la Llave–Seara shadowing theorem. The numbering differs in the [journal layout](https://web.mat.upc.edu/tere.m-seara/articles/GideaLLSCPAMLegal.pdf).

A useful reduction was the reflection-symmetric period-four cell, with central kinetic weight two. A single local scattering channel suffices once the inner map is recurrent. Cutting off at a bound on individual actions would leave a concern about uncontrolled intermediate motion in a shadowing theorem. I used a cutoff in total uncoupled energy instead, then recovered the physical orbit by conservation. The finite-energy construction follows after the visit times have been chosen.

Ran `python -I -B -X utf8 check.py` with NumPy and SciPy. For parameter m=0.09 the splitting derivative was about -0.06349 and the action coefficients were about -0.03183 and +0.03183. Other amplitudes and the exact chain reduction are in [the output](check_output.txt). The quadrature is a check of leading terms only. There is no supplied verifier. The argument uses established invariant-manifold theory and requires expert review. This summary omits the full agent trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
