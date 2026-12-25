# Research log for PC-7374

24 December 2026 (UTC+8). I used the submitted point-source estimates of Titov in #5294 and compared the statement of #5295. Both already address the macroscopic shape or density. I therefore asked for a fluctuation observable that does not require resolving the full random interface. I checked related work on harmonic fluctuations for internal DLA, in particular Jerison, Levine and Sheffield.

A sum of harmonic functions has zero drift but tracking its quadratic variation would involve the random jump field. A product of affine functions of the particle values keeps zero drift and its terminal logarithm contains the desired quadratic statistic. Stopping at a larger sphere bounds the product without a jump-count estimate. The upper local density estimate (4) in #5294 and conservation suffice for the error rate. The empirical LLN version works without that rate. The hypotheses about the shape are explicitly imported.

I tested the stopped identity for two particles with sleeping, reactivation and early exits on a finite disk. I used an exact discrete correction for the fourth-degree test. See check.py and the recorded numerical residuals. No extrapolation from two particles enters the limit proof.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007374/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:52+08:00 to 2026-12-24T06:10:53+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
