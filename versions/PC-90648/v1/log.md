# PC-90648 research log, 23 December 2026, UTC+08

* 16:23–16:24. Fetched the question and prior submissions. Issue 5011 posed the problem. No earlier solution appeared in the acceptance index or issue search. Opened Hairer–Mattingly on energy dissipation and identified the obstruction to an ordinary spectral argument.
* 16:34–16:36. Investigated a high-energy central oscillator as a bottleneck. A one-shot estimate using a hot initial state would require quantitative stationary tail information. Replaced it by iteration of fixed-duration return blocks, with the high-energy scale chosen after the block length. Worked out a mixed generating-function expansion in which endpoint momentum enters first at an order depending on distance. The narrow return strip must follow the corrected energy rather than the bare one.

* 16:36–16:38. Wrote the proof. In order n the fastest way to reach an arm variable alternates between the kinetic cross term and the adjacent spring derivative. Thus at bath distance r the momentum derivative of the corrected energy starts at order epsilon^(2r-2). The limiting Brownian motion is orthogonal to the arm drivers. A compact-set minorization argument and the boundary likelihood complete the time iteration.
* 16:38–16:39. Ran python -I -B check.py. Exact linear transfer tests passed for distances 2–9. Numerical quadrature and Fourier primitives on the limiting quartic oscillator gave nonzero variances for the four tested harmonics of the averaging recursion. These are consistency diagnostics, not a spectral-gap calculation.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090648/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:58:00+08:00 to 2026-12-23T16:58:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [check_output.txt](check_output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
