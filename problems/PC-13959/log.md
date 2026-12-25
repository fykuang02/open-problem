# PC-13959 research record

* 2026-12-23 17:14:54 UTC. Read the single-time classification in #2934. Comparing dimensions between neighboring odd lengths leaves only the spin-half copies at 1, 3 and 7. The sign of the Ising diagonal differs on the copy at 3. I will test this by direct dihedral orbit enumeration and by comparing traces with the physical Floquet matrix.
* 2026-12-23 17:15:26 UTC. The orbit enumeration through t=15 verifies three shared doublets with signs +, −, +. Two peripheral modes in the mixed tensor at times 1 and 3 give their alternating covariance. An integral sum of squared symmetry defects supplies a uniform, though small, lower bound on the spectral deficit.

[Selected tool events](trace/events.jsonl) give UTC timestamps, public searches or lookups, edits and offline check output. Entries are excerpts with local directory names removed. Research notes are separate from tool events.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013959/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:22+08:00 to 2026-12-24T01:35:22+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
