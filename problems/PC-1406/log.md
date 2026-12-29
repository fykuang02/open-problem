# Public research notes

2026-12-30T04:30:21+08:00 · Compared the [official card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001406/), the accepted catalogue and an all-state GitHub search for PC-1406. Prior A grades belong to the earlier results only.

- [#353](https://github.com/OpenRSI-Foundation/physics-commons/issues/353) [PC-1406] Solution: Exponential passive qubit storage with exponentially decaying equilibrium conditional mutual information

2026-12-30T04:36:12+08:00 · Read the separation claim and identified the need to track entropy resources of the prepared state separately from equilibrium correlations.

2026-12-30T04:45:11+08:00 · Replaced the 8L^4 independent sheets by 8L^3 line-sharing sheets. Derived a joint contour moment to delete dependent syndrome components and a five-dimensional chain count allowing revisits. An initial strict arithmetic comparison was actually equality and was corrected in the script. The toy check passed 81 sign comparisons. No equilibrium encoder is obtained.

2026-12-30T04:47:25+08:00 · A consistency check caught that the script used a smaller exponential moment than the proof. Corrected the test to the 24th binary exponent and squared walk-start count. Added dense comparisons for all 256 subsystem entropies in a shared-control CSS example. All passed.
