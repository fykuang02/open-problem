# Research log for PC-4003

- 2026-12-24 11:58:25 UTC  Read the problem, references and public contribution search. No earlier matching submission found. Use wave packets for the vacuum, one-photon and two-photon sectors, with drive-only propagation and triangular source terms. Compare their low-order field moments against an independent small-system implementation and estimate accuracy as the emitter size grows.

- 2026-12-24 12:10:46 UTC  For a scalable exact test choose a time-dependent bond pattern A-B-A in an extended Hubbard chain. Each bright bond has a driven two-site problem throughout a full optical pulse. A shared creation-variable polynomial through degree two composes across simultaneous bonds. Expanding the middle layer on sixteen matrix units then bounds the spatial bond dimension independently of emitter length. A separate global four-site integration can test the full generating function.

- 2026-12-24 12:11:59 UTC  The initial 4-site full-chain comparison agreed within 3e-10 in the Gram matrix. The coarse 1e-8 integration failed the norm threshold at 64 sites, so tightened it instead of normalizing away the error. Test exact length dependence of raw second cumulants and connected mode-number covariance from the finite cone.

- 2026-12-24 12:13:58 UTC  With coarse tolerance 1e-9 and fine tolerance 1e-11 the entire size sweep passed. The fifth-harmonic quadrature coefficient is negative and the intermode number covariance is positive throughout. Extrapolating from 20 to 26 sites using finite-cone cumulants agreed with the independent long-chain contraction through 128 sites. The pulses are bond switched, not the source's unswitched long laser pulse.

## Independent check

At 2026-12-24T19:56:44+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-004003/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:42+08:00 to 2026-12-24T20:15:51+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).

## Revision for issue 6588

- 2026-12-25 05:43:28 UTC  Checked Sec. III C and Eqs. (2), (10), (37), (38) of arXiv:2512.14174. Use the exact field relation F0=t0/a, ten cycles and the correlated eight-site ground state. Compare the linear-current source with unscaled Fock evolution retaining creation and annihilation, including a cutoff and time-step test. Separate the switched-pulse theorem from this finite-size comparison.

- 2026-12-25 05:46:41 UTC  The 4+4 sector yields a ground energy 29.36027841361 hopping units. Three verified signed permutation symmetries reduce the dynamics exactly to dimension 209. The preliminary interaction-picture DOP853 result and the unscaled, bidirectional Fock amplitudes agree on the two variance shifts, both components of the normal correlation and the number covariance. Couplings amplified by factors 500 and 1000 resolve the finite-coupling correction.

- 2026-12-25 05:49:54 UTC  Completed v2. The separate adaptive source and refined Fock calculation agree to about 1.02e-11 for the first four real components and 5.83e-10 for scaled number covariance. Time-step and photon-cutoff comparisons are in uniform8.txt. An isolated rerun of check.py (7.10 s) and uniform8.py (30.43 s) matched both stored outputs line by line with no stderr. The size claim is limited to the switched model. Selected commands and results are in [revision records](trace/revision.jsonl).
