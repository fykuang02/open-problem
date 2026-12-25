# PC-6384 · Research record, 23 December 2026 (UTC+08)

- 16:21–16:27. Downloaded the founding catalogue and contribution index. Ran prior.py for PC-6384 and checked both ordinary and padded identifiers. Read the problem and sources on PXP energy dynamics.
- 16:27. Read the original dynamical question and the finite-temperature follow-up. The requested infinite-time limit cannot be inferred from a finite-time fit. Look for a quantitative thermodynamic constraint or a controlled comparison.
- 16:42:21. Use the energy current as a trial vector in Fourier space. A local time derivative subtracted from it reduces the long-wavelength speed bound. Compute the residual in the exact thermodynamic trace with Fibonacci cylinder probabilities.
- 16:43:05. Contracted overlapping transition dictionaries up to 16 sites. The normalized projected speed decreases through 0.78615, 0.71819, 0.67755, 0.65507. Verified the Gram determinants and equations over Q(sqrt(5)).

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006384/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:58+08:00 to 2026-12-23T16:58:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
