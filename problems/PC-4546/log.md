# PC-4546 · Research record, 23 December 2026 (UTC+08)

- 16:21–16:27. Downloaded the founding catalogue and contribution index. Ran prior.py for PC-4546 and checked both ordinary and padded identifiers. Read the problem and sources on number entropy.
- 16:27. Focus on an upper bound for the thermodynamic average and on a criterion that can distinguish very slow moment growth from unbounded entropy. Jensen alone loses the distinction between a rare large transfer and typical mixing.
- 16:36:43. After reading arXiv:2112.12987, treated the two-level formula as prior work. Plan a finite-order local normal form on an enlarged cut block with one allowed resonance vector. A second independent small denominator has negligible probability. Use a change of detuning variable to avoid multiplying frequency errors by time. python -I -B check.py compares the closed phase integral to direct double quadrature.
- 16:43:07. Retained the order of limits in the statement. The detuning change of variables must precede the large-time limit. Independent quadratures agree for the limiting coefficient.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004546/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:58+08:00 to 2026-12-23T16:57:58+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
