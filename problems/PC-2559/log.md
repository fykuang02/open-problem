# PC-2559 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

19:42  Study the frequency-dependent free-end response separately from the bulk conductivity of #2049.
19:43:31  Read BOUNDARY_RESPONSE.md of #2049. Its full resolvent estimate by momentum parity permits an expansion at all fixed orders via a local polynomial recursion. Use Gaussian chaos with the raw coordinates for the spatial estimates.
19:44:48  Checked harmonic finite differences for 12 to 128 sites. Rechecked lack of complex conjugation in the derivative and finite-volume Wick conversion. No claim on the driven steady state.
20:03:57  Low-frequency check. On odd total polynomial degrees the harmonic inverse should be bounded down to zero frequency. Approximate independent canonical rotations by bounded-length commutators of local fields, uniformly in volume.
20:05:25  Proved the uniform harmonic inverse on each bounded odd polynomial sector by the local rotation brackets and a band approximation of the inverse square root of K. This gives the exact joint cold and slow driving limit. Checked the harmonic coefficient.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002559/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:07:54+08:00 to 2026-12-23T20:07:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
