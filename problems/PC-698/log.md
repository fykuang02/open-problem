# PC-698 research log

2026-12-23 (UTC+08:00). Selected research activity and checks.

20:26  Compare resonant-band evidence with the quantifiers on general multimode preparations. Examine dilute synchronized periodic excitations.
20:31:41  Use a two-interval continuous disorder with a gapped lowest band and large fixed pinning. Prove pure point localization directly by fractional moments and a change of variables in one mass. Continue sparse high-frequency oscillations with volume-uniform sup and square-sum estimates.
20:33:03  Zero displacement fixes total energy by a continuous frequency choice. Verified that the two separate phase estimates survive turning points, and checked the disorder derivative and mode participation diagnostics.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000698/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:26+08:00 to 2026-12-23T20:48:26+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
