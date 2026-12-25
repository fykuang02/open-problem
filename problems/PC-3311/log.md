# PC-3311 · Research record, 23 December 2026 (UTC+08)

- 16:21–16:27. Downloaded the founding catalogue and contribution index. Ran prior.py for PC-3311 and checked both ordinary and padded identifiers. Read the problem and sources on giant-string breakup.
- 16:27. The example nearest-neighbor plus second-neighbor interaction is weakly integrability breaking. Separate a mechanism for actual dissociation from a norm for a generic approximate charge. Target the size dependence of the isolated string channel first.
- 16:33:12. Factored the nearest-neighbor quadratic form in gap coordinates. The correction 4H1-H2 is locally the rank-one second difference in each minority-spin subspace. Tested compact vectors for s=2 to 6 including momentum pi via python -I -B check.py. Maximum residual below 9e-14. Target a uniform perturbation interval via a discrete Hardy inequality.
- 16:43:06. Completed the size-uniform isolation estimate in the fixed-momentum sector. Checked the scope of the all-time leakage statement. No bath scattering input is available.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003311/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:57+08:00 to 2026-12-23T16:57:58+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
