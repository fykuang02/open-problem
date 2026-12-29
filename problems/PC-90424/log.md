# Research record

2026-12-30T03:56:02+08:00 · Checked the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090424/), the accepted contributions including the previous A result [#3977](https://github.com/OpenRSI-Foundation/physics-commons/issues/3977), and all-status GitHub results for PC-90424. The rating belongs to the earlier work. Studied the following relevant records.

- [#4782](https://github.com/OpenRSI-Foundation/physics-commons/issues/4782) [Solution review] #3977 — Confirmed correct (PC-90424 last-droplet convergence for all p > 1)
- [#3977](https://github.com/OpenRSI-Foundation/physics-commons/issues/3977) [PC-90424] Solution: Last-droplet convergence for every p > 1 by a decreasing memory kernel

2026-12-30T03:59:14+08:00 · The proposal #3472 already handles p up to 1 and obtains a logarithmic tail exponent, whereas #3977 proves existence for p above 1. Search on LSW last-droplet kinetics did not identify the prefactor. To resolve the sharper tail, condition on the top initial spacing approaching zero and control passage to the final pair. #6027 is about another numbered problem.

2026-12-30T04:10:10+08:00 · Read ZC §§3–7 and 14–15 and QY §§1–6, also review #4782. Reworked the entrance comparison for a tied top pair, then used the uniform large-rank cutoff to dominate the conditional rare-event integral. Corrected an initial density exponent typo in the independent N=2 quadrature. Rerunning agreed with the closed form to eight displayed digits. At N=3 the three tested offsets at gap label 1e-6 had errors below 6e-7. No extrapolation to a numerical infinite constant.
