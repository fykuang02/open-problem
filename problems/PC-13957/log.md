# PC-13957 working log · 24 December 2026, UTC+08

* 01:39–01:44. Read the statement challenge and the pinned prior result #4283. Its perturbed dynamics can remain in a new protected tower. The issue is to separate persistent oscillations from concentration on a few new energies.
* 01:56–01:58. Considered a dynamical spin symmetry with a dispersing auxiliary quench. Retained only the projected spin rotation on the embedded subspace. Read the scar and effective-dimension literature and the transverse-field Ising quench formula. Distinct single-pair branch points rule out identities between many-body sums, including at a fixed transcendental coupling by algebraic elimination. The commutator observable handles stationary comparisons.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013957/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T02:05:50+08:00 to 2026-12-24T02:05:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
