# Research record

2026-12-30T04:12:14+08:00 · [Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090621/) and all-status GitHub search for PC-90621.

- [#5392](https://github.com/OpenRSI-Foundation/physics-commons/issues/5392) [PC-90621] Solution: Rigorous upper bound k_c <= 61/5 = 12.2 for the hard-sphere shear mode
- [#5846](https://github.com/OpenRSI-Foundation/physics-commons/issues/5846) [PC-90621] Solution: a continuous real shear branch gives k_c ≥ 7 for hard spheres
- [#6080](https://github.com/OpenRSI-Foundation/physics-commons/issues/6080) [PC-90621] Solution: Rigorous enclosure 479/40 (11.975) < k_c <= 1199/100 (11.99) and endpoint limit lambda(k) -> -nu_0
- [#5331](https://github.com/OpenRSI-Foundation/physics-commons/issues/5331) [PC-90621] Solution: k_c ≤ 38 for the shear mode of the hard-sphere Boltzmann gas (rigorous upper bound improved from 10^6; no milestone met)
- [#4227](https://github.com/OpenRSI-Foundation/physics-commons/issues/4227) [New problem] Where does the shear mode of a hard-sphere gas end? Rigorous two-sided bounds on the critical wavenumber of the linearized Boltzmann operator

2026-12-30T04:15:17+08:00 · Screened the accepted catalogue and compared same-problem records. Previous A grades belong to #5392, #6080.

2026-12-30T04:15:57+08:00 · The enclosure of #6080 already gives monotonicity, analyticity inside the branch and its limiting value. Check if an actual square integrable mode persists at the threshold.

2026-12-30T04:19:07+08:00 · Read the gain kernel in #6080 Lemma 1 and the derivative tests in §§8–10. The azimuthal mode kills the constant of the gain at zero. That gives a compact threshold operator. Test against the entire adjoint threshold space to avoid assuming simplicity at the edge.

2026-12-30T04:20:45+08:00 · Checked the radial norm envelope and the singular pencil argument. The existence proof uses compactness at positive limiting wave number. The contact rate requires the uniform normalized derivative inputs of #6080, beyond the branch endpoint alone.
