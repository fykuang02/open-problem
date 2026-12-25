# PC-3749 · work record

2026-12-24T21:48:13+08:00 — Retrieved the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003749/) and searched the index and GitHub. Listed solutions: 0. Search issue numbers: [].

2026-12-24T13:52:04.900+00:00 — Compare the smooth phase approximation with the microscopic complex diffusion at a fixed spatial cutoff. Check whether unwrapping actually produces a variable with finite variance. Consider winding tails at arbitrarily small positive noise, even for a stationary law.

2026-12-24T13:59:04.677+00:00 — The radial power identity for planar Brownian motion gives a cusp at the origin of the angular characteristic function. Transfer infinite second moment to the interacting ring by an inverse density in L2 on a short interval. Also analyze the actual coherence spectral correction in the one-cell reduction.

2026-12-24T14:00:52.147+00:00 — The saturable drift beyond linear loss is bounded, so each finite-ring semigroup is a compact perturbation in the Gaussian reference space via conditional Girsanov and the Mehler kernel. At small hopping the one-charge ground cluster splits into simple momentum sectors. This gives a controlled coherence expansion even though the continuous winding has no variance.

2026-12-24T14:02:50.634+00:00 — The polar-power martingale gives the cusp without a formula for the winding density. The stationary charge-one expansion is implicit for interacting rings. For one cell, the first excited radial pole has nonzero residue by its unique node. Checked the radial forms at three meshes.

2026-12-24T14:02:52.060+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

2026-12-24T14:07:56.222+00:00 — Added a weak-noise comparison in the one-cell problem. The radial form bounds the linewidth above and the ground-state transformation controls the exterior mass for the lower estimate. Fixed-lag principal angles have orthogonal increments and the same leading half-variance rate.

2026-12-24T14:07:58.045+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

## Independent check

At 2026-12-24T21:48:13+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003749/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T22:15:37+08:00 to 2026-12-24T22:15:39+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
