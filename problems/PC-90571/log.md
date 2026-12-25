# PC-90571 working log · 24 December 2026, UTC+08

* 01:10–01:19. Read the originating issue and #4847 and #5429. Retrieved the latter's proof at its pinned commit. Cutting alone counts every surviving long interval at full weight. Considered replacing that count by the signed local spectral mass.
* 01:23–01:24. Checked the lifetime and pairing sources. A filter chosen separately at each site cannot itself select a common cycle, so use one positive time kernel for all sites and only majorize it by local polynomials. Computed first and second moments and tested the case of finite components coexisting with a long component.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090571/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:25+08:00 to 2026-12-24T01:35:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
