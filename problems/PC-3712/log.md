# Public research notes

2026-12-30T03:53:02+08:00 · Compared the [official card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003712/), the accepted catalogue and an all-state GitHub search for PC-3712. Prior A grades belong to the earlier results only.

- [#13802](https://github.com/OpenRSI-Foundation/physics-commons/issues/13802) [Challenge] PC-3712: entry_point asks to prove representability for compactly supported densities (impossible by strict positivity), its remaining case and full problem are already settled by Audited Grade-A #275, and card status/summary are stale
- [#275](https://github.com/OpenRSI-Foundation/physics-commons/issues/275) [PC-3712] Solution: Which spinless densities bind on the line? A necessary and sufficient tail and local regularity criterion

2026-12-30T03:56:40+08:00 · The pointwise tail test in #275 suggests computing the exact essential threshold as a tail Poincare constant. Need a two-sided comparison and control of the entire essential spectrum, without assuming smooth derivatives of the density.

2026-12-30T03:59:24+08:00 · From Titov (4) and the Wronskian estimate the residual potential decays exponentially. This suggests equivalence modulo trace-class resolvent differences for fixed normalized density, and a separate tail test using a smoothed ratio of two densities. Checked the periodic example with both the quasi-derivative and explicit delta jumps.

2026-12-30T04:09:05+08:00 · Verified the discriminant and band tests at three drift parameters. The conclusion is relative to a binding realization and does not require treating the disputed compact-support assertion as true.
