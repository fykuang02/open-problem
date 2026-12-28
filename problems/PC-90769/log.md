# Research log, PC-90769, 2026-12-28 UTC

- 15:40–15:43. Read the question, initial spectral milestone and accepted summary. Checked the critical FK and exchange references, including [planar Ising magnetization](https://arxiv.org/abs/1307.3926).
- 15:43–15:45. Read [#6455](https://github.com/OpenRSI-Foundation/physics-commons/issues/6455) and the associated spectral appendix. Compared the Fourier subspace estimate with a kernel built from several blocks using the reserve-square bound. Checked the time normalization in [#5746](https://github.com/OpenRSI-Foundation/physics-commons/issues/5746).
- 15:45–15:47. Wrote the exponential spectral count and the three time-domain bounds. Checked the frame trace, sign averaging and the discrete gradients with a standard-library program. At 15:47 the finite tests passed.

Only the consequences of the cited static bounds are proved here. The eight-site calculation tests the exchange identities, not critical scaling.
