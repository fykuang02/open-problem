# Research record

2026-12-30T03:56:02+08:00 · Checked the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012570/), the accepted contributions including the previous A result [#7182](https://github.com/OpenRSI-Foundation/physics-commons/issues/7182), and all-status GitHub results for PC-12570. The rating belongs to the earlier work. Studied the following relevant records.

- [#7182](https://github.com/OpenRSI-Foundation/physics-commons/issues/7182) [PC-12570] Solution: the AMB+ planar interface is linearly stable to normal perturbations at all finite lambda, zeta

2026-12-30T03:59:14+08:00 · Compared #7182 with Fausti et al. on transverse capillary modes (arXiv:2103.15563). Retain transverse wavenumber q. Inverting the screened mobility suggests a rank-one solvability condition on the adjoint zero mode. The leading integral of the forcing vanishes, so use a derivative of the screened kernel instead.

2026-12-30T04:01:15+08:00 · The screened resolvent times a quadratic residual samples distances of order 1/q. A purely local series misses a term from this scale. Added two limiting bulk constants and recomputed the passive fourth-order coefficient −11/18. An independent FFT power iteration on a large periodic box approaches this value at both grid spacings. Replaced cosh by the equivalent exponentially stable expression for large arguments.
