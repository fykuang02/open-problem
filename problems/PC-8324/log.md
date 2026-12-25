- 2026-12-24T05:56:49.0446458+08:00 Read #4376 proof and the card. Existing delays scale microscopic terms by a small factor on an active subsystem, or exploit sign reversal. Test an autonomous dimerized Majorana path at constant microscopic couplings. Two near-zero modes may produce simultaneous order-one plateaux through edge tunneling. Need distinguish the finite-time window from a mere level crossing and establish that physical sites have no locally passive factor.
- 2026-12-24T05:57:37.5639031+08:00 Literature confirms earlier edge-state OTOC oscillations and graph bounds. Improved proposal to arbitrary target scales from N to exp(cN), with every two-spin term unitarily equivalent and no coefficient tending to zero. Concentrate strong active bonds at both ends. The inverse bidiagonal hopping matrix then has one dominant corner detected by its Frobenius distance to a rank-one matrix. A single finite control at the source can broaden the simultaneous tolerance window by dephasing.
- 2026-12-24T05:58:58.1890284+08:00 Ran python -I -B -X utf8 check.py. At six spins and phase pi/4 the direct OTOCs spanned [1.989560,1.997317], with hopping discrepancy 1.12e-11. Nine scaled inverse tests passed. The final proof adds an explicit first-entry lower bound and a separate controlled extension for longer windows.
- 2026-12-24T06:08:52.1945914+08:00 Read #2962 in full context. Its driven sign reversal is separate from the static construction and is now cited directly. Reproduced output.txt on a second run.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008324/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:52+08:00 to 2026-12-24T06:10:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
