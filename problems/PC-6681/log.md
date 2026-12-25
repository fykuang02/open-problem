# PC-6681 · Research record, 23 December 2026 (UTC+08)

- 16:21–16:27. Downloaded the founding catalogue and contribution index. Ran prior.py for PC-6681 and checked both ordinary and padded identifiers. Read the problem and sources on integer quantum Hall marginal flow.
- 16:27. Read equations (4), (5), (15), (16) and Appendix B of arXiv:2101.01716. Keep the quadratic feedback that is absent in the integrable simplification of Appendix B. Try the ratio of the quadratic driving term to the cubic restoring term.
- 16:33:12. The triangular zero-feedback formula gives a different exponent. Integrated in log detuning and compared DOP853 with RK45 via python -I -B check.py. At x0=0.1 the secant is 2.56818311 for [0.01,0.03]. For B=40 the prefactor ratio is only 0.299604 at 1e-4. The full transition requires a later scale. Wrote the logistic-coordinate proof and included smooth remainder terms.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006681/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:58+08:00 to 2026-12-23T16:57:59+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
