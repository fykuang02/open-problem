# PC-90627 · 23 December 2026 (UTC+08)

- 18:08–18:12. Located the problem and the posting in issue 5023.
- 18:23–18:24. Compared exact dephasing with the role of the saddle in the existing methods. Use a local Fourier inverse of the Ising commutator, retaining its zero frequency. Energy and spin flip constrain the retained part. Check which coefficients survive for the two-site density matrix.
- 18:25:37. Derived the grade-zero remainder estimate and resonant-bond bound. Tested the first two transverse coefficients and the energy identity by keeping entire finite energy eigenspaces.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090627/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:43+08:00 to 2026-12-23T18:48:44+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
