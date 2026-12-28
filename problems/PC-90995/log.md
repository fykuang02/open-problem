# Work log for PC-90995, 28 Dec 2026 UTC

- 15:41–15:45. Checked the Maxwell protocol, the proposal [#8955](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955), [Soga's result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9743), and the [experimental motivation](https://arxiv.org/abs/2612.05461).
- 15:48–15:50. Compared the narrow-band fourth-derivative estimate with a reparametrization by a tilted logarithmic derivative. Tested the central and outer bounds as functions of bandwidth and chose 5/4 and 4/25.
- 15:50–15:52. Verified both numerical margins with exact fractions, wrote the proof for positive mixtures and checked the derivative signs and the cumulant factors. The certificate uses no optimization or spectrum sampling.

The check concerns this theoretical objective, with no inference about individual data sets.
