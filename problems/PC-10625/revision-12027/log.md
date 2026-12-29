# PC-10625 research record

28 December 2026 UTC. Edited record.

- 08:10–08:23. Retrieved [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010625/) and checked the issue, thread and accepted-result indexes. No earlier match was located.
- 08:23–08:25. Consulted [Gerharz and Evers](https://arxiv.org/pdf/2510.00970), especially Eqs. (14), (16), (25) and the finite-size appendix, and [the 2026 presentation abstract](https://www.lasphys.com/workshops/book-of-abstracts/2026/talks/3993.html). Searched for measured finite-chain collective shifts and angular effects. Did not identify an experimental chain scan for this inversion.
- 08:25–08:28. Pair counting and summation by parts showed why the forward response suppresses the oscillation. Derived the adjacent-site inversion for complex dark slopes. An intensity-only attempt loses the Fourier phases. Ran the original check.py using Python 3.14, including odd and even arrays, dark intensities and synthetic coherence lengths. Original output. Wrote the phase and angular calibration requirements.

## Revision for [#12027](https://github.com/OpenRSI-Foundation/physics-commons/issues/12027#issuecomment-8174706089)

29 December 2026 07:37 UTC. The entries above refer to the [original version](https://github.com/fykuang02/open-problem/blob/99812cdc83d0be33679fe2162623944d827b8e85/problems/PC-10625/log.md).

Compared the transverse kernel and amplitude conventions in [Gerharz and Evers](https://arxiv.org/pdf/2510.00970#page=9) and [Longo and Evers](https://arxiv.org/pdf/1408.2961#page=3). Fixed the coefficient in the generator. Added an independent test of the real part by angular moments at four separations, including the small-separation limit. Recomputed all chain lengths, the attenuated case, leakage and norm bounds and the full 12th-order one-lifetime propagation. The initial dark slope magnitude at site count 64 is 0.00200020 and the one-lifetime intensity relative to initial forward is 1.47894e-6.

Run `python -B -I -X utf8 check.py` here to reproduce the [revised output](check_output.txt). The checks are finite diagnostics.
