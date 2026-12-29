# Public research notes

2026-12-30T04:12:11+08:00 · Compared the [official card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090572/), the accepted catalogue and an all-state GitHub search for PC-90572. Prior A grades belong to the earlier results only.

- [#5153](https://github.com/OpenRSI-Foundation/physics-commons/issues/5153) [Challenge] PC-90572: Finite-range perturbation radius is unspecified across the thermodynamic limit
- [#4820](https://github.com/OpenRSI-Foundation/physics-commons/issues/4820) [PC-90572] Solution: Stable period doubling in a smooth Langevin oscillator lattice with a joint Toom fault bound

2026-12-30T04:16:52+08:00 · Read #4820 and the clarification #5153. Bounded disturbances are already controlled without using a range. Consider correlated reservoirs using convex comparison to independent drivers. Look separately at a synchronized bath with an extensive covariance eigenvalue.

2026-12-30T04:22:11+08:00 · Derived joint fault bounds by completing the covariance on a larger space and applying conditional Jensen. For the counterexample, reduced to two driven synchronous registers and obtained a compact overlap via bounded Girsanov drifts. Checked the comparison for predictable signs and the free covariance determinant.
