# PC-90766 · work record

2026-12-24T19:04:08+08:00 — Retrieved the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090766/) and searched the index and GitHub. Listed solutions: 0. Search issue numbers: ['5813'].

2026-12-24T11:05:20.075+00:00 — Study the unsigned local current spectral measure instead of the signed real-space correlations. Look for a two-way Tauberian criterion with the right constant and a controlled finite-volume replacement. The actual low-frequency asymptotic is the unproved step.

2026-12-24T11:05:48.177+00:00 — Use positivity to bound V(t) by 8 t^2 A(1/t). The square root of the variance is a Hilbert norm of an integrated stationary current, giving a modulus of continuity. This avoids a monotonicity hypothesis in the reverse direction of Laplace inversion. Check constants by independent finite-chain quadrature.

2026-12-24T11:05:48.894+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

2026-12-24T11:19:01.829+00:00 — During independent review of the milestones we found a stronger link using the spatial covariance of the integrated bond current. Its Fourier transform is positive even for signed spin correlations. The zero mode is bounded by summing a linear light cone, and time blocks plus the continuity equation bound the reverse direction. Added a periodic Fourier-mode check of the identities. These finite rings test the formulas, not their asymptotic exponents.

2026-12-24T11:19:02.597+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

## Independent check

At 2026-12-24T19:04:08+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090766/), contribution index and GitHub searches were checked. The search returned 1 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:20+08:00 to 2026-12-24T19:28:21+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
