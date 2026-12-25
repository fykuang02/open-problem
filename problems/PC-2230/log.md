# PC-2230 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

20:26  Look up the East-chain nested plateau literature and inspect the claimed effective transition scales.
20:37:54  In the high-density periodic East chain two vacancies give a half-line relative problem. At small center hopping there are two bound branches. A local fourth-order normal form should compare this pair-return observable to the exact chain on growing scaled times.
20:39:53  Verified the spin-flip commutator exactly on 128 states and compared seven relative hopping values with the full pole plus band spectral formula. Checked that the local error is below the 1/s signal when s=o(lambda^(-2/3)).

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002230/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:25+08:00 to 2026-12-23T20:48:26+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
