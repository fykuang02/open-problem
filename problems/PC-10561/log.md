# PC-10561 research log, 23 December 2026, UTC+08

* 16:23–16:25. Retrieved the problem, checked both number formats on GitHub and searched the current contributions index. No earlier matches. Opened Koterle, Prosen and Zhou and searched for later work on low-temperature solitonlike trajectories. The observed moving streaks suggest testing exact relative equilibria of the uncut equation. A vacuum tail makes the first integrals of translation and precession incompatible for nonzero speed.

* 16:31. Rechecked equations (1)–(5) of arXiv:2601.19894. Derived the precession and translation first integrals and a cubic quadrature for the square root of the spin deficit. Looked at the two positive roots and integrated the acceleration over a period, which fixes the axial polarization of a moving train. Searched for related quartic-spin soliton work. The result below is restricted to rigid trajectories or small residuals.

* 16:32. Tested three trains by turning-point quadrature and direct residuals with python -I -B check.py. The initial convergence test at steps 0.0002 and 0.0001 did not pass, consistent with subtraction or interpolation noise. The pair 0.002 and 0.001 showed clear decrease and passed. Verified the three-mode coefficient by a 96-point diagnostic averaging the leading trigonometric polynomial, giving 2.000000000000003. The proof instead uses exact coefficients.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010561/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:59+08:00 to 2026-12-23T16:57:59+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [check_output.txt](check_output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
