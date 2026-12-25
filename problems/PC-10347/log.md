# PC-10347 · 24 December 2026 · UTC+8

05:53–05:55. Read #3081 including the zero-rate trial and killed-walk comparison. Also read challenge #5979, which asks for information about the center without exhaustion hypotheses. The density implication under the original assumptions is already settled. Looked up the stationary sampler and interval regularity. The interval results alone cannot control a prescribed site.

05:55. At the first trial, deleting the reserved particle gives exactly the sampler with that site transparent. This permits an iteration of the neighbor term along self-avoiding paths. Reserve a particle at an occupied neighbor through all returns of the first excursion, not just its first step. In one dimension the string of transparent sites behind the tip behaves as a finite resistor, approaching perfect return for a long string. Check small finite intervals by comparing the bound with a direct stationary computation.

05:57. Corrected a potential pitfall in the first draft. Deleting the held particle leaves an initial hole. All descendants are defined with that same hole set in their initial condition, and only the root uses stationarity. Exact one-to-three-site tests at three rates passed. The 24-term lower bound at rate one is about 0.660512.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010347/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:52+08:00 to 2026-12-24T06:10:52+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
