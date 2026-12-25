# PC-3305 · 23 December 2026 (UTC+08)
- 20:01:33. Use the current primitive method of PC-10188. Seek a vector bilocal charge with first-order counterterm for second-neighbour exchange. Check signs, the cutoff bands and the overlap cost of time averaging.
- 20:03:32. The correction 2g times the adjacent cross product cancels the central first order term. Verified the full translation-class identity exactly for four cutoffs and three couplings. For thermal uniformity use stretched-exponential finite-interval clustering with two short boundary expansionals. Compare the overlap by moving time integration onto the current.
- 20:06:13. Derived the primitive overlap error by stationarity, with cost g^2 W(R). Optimizing at R near t^(4/5) gives growth up to the time scale |g|^(-10/3). This gives only a constraint on a signed moment at fixed positive temperature.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003305/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:50+08:00 to 2026-12-23T20:02:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
