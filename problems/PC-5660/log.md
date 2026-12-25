- 2026-12-24T05:54:42.8014987+08:00 Read the ring-sector problem and same-problem #3005 section 4 (the periodic lift proof), and opened Gioia–Wang and Liu–Yi–Zou. Goal is a uniform fidelity gap from a criterion that only uses local matrix algebras and reduced states on the original ring. A growing cover risks losing the gap to the 1/L momentum spacing.
- 2026-12-24T05:54:42.8074815+08:00 Use a common translated collar unitary at both ends of intervals, and require nearly pure marginals. Fusing neighboring intervals produces scalar phases. Their antisymmetric ratio is approximately multiplicative. Test whether a uniformly stable phase estimate holds on integer intervals by periodic extension and Fourier averaging.
- 2026-12-24T05:55:23.5465132+08:00 Resolved the phase estimate by correcting a character on the interval to a periodic function, then applying a finite Fourier argument twice. Test a controlled-phase chain with cubic gauge, noisy phases with wrap correction, and worst small momentum shifts. Ran python -I -B -X utf8 check.py.
- 2026-12-24T05:56:47.4630332+08:00 Exact checks passed for 3,600 fusion amplitudes and all queried characters up to ring 4096. Wrote the original-ring proof, including a translated collar comparison at two midpoints and the truncation argument for bounded-time power-law evolutions. The gap is existential.
- 2026-12-24T06:08:44.6458475+08:00 Rechecked the contribution author field against the accepted solution snapshot. Corrected the attribution for #3005 to Qingyun Qian.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005660/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:54+08:00 to 2026-12-24T06:10:55+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
