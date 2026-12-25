# PC-12895 log, 24 December 2026 (UTC+08)

Checked Qian and Yu #5116. Their marked-swap rotation changes one-site translation and the chirality tangent is odd under time reversal. Look for a pairing that respects translation by one physical rung and time reversal and admits a test of whether the second-order perturbation is removable.

Use the three-cycle of a spin tube. An odd logarithm of the cycle has eigenvalues 0 and ±1. On a two-rung interaction the cyclic selection rule permits just one nonzero absolute frequency, three. This gives an exactly circular orbit and real orthogonal time-reversal-preserving rotations. Test non-removability on the ferromagnetic product multiplet of the separate legs. A one-down rung spreads to three positions under a half-angle rotation, lifting this multiplet extensively. Check all identities on two rungs and verify the splitting by an independent quadrature.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012895/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:51+08:00 to 2026-12-24T04:09:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
