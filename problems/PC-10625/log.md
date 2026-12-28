# PC-10625 research record

28 December 2026 UTC. Edited record.

- 08:10–08:23. Retrieved [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010625/) and checked the issue, thread and accepted-result indexes. No earlier match was located.
- 08:23–08:25. Consulted [Gerharz and Evers](https://arxiv.org/pdf/2510.00970), especially Eqs. (14), (16), (25) and the finite-size appendix, and [the 2026 presentation abstract](https://www.lasphys.com/workshops/book-of-abstracts/2026/talks/3993.html). Searched for measured finite-chain collective shifts and angular effects. Did not identify an experimental chain scan for this inversion.
- 08:25–08:28. Pair counting and summation by parts showed why the forward response suppresses the oscillation. Derived the adjacent-site inversion for complex dark slopes. An intensity-only attempt loses the Fourier phases. Ran [check.py](check.py) using Python 3.14, including odd and even arrays, dark intensities and synthetic coherence lengths. [Output](check_output.txt). Wrote the phase and angular calibration requirements.
