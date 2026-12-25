# PC-90619 · 23 December 2026, UTC+08

18:53–18:58  Read the new project instructions, catalogue and contribution lists. Checked the public issue search snapshot. Checked the old barrier construction and identified the larger #5248 bound 29/36. Target a stronger lower bound for the same fair-pair model.
19:02:30  Opened both prior proofs #5247 and #5248. Tested keeping every right count at the best flux and alternatives with one extra unit of flux. A short bounded window works best at the larger right-count end. The earlier simulations are exploratory only. Plan an exact finite-state Bellman certificate with exhaustive dyadic transition counts.
19:06:01  The width-seven exact policy gave an upper loss 126773 ppm. Width eight gave 122003 ppm on 6,561 reachable states with 4,616,638 nonzero edges. Replaced the loose test threshold by the final integer certificate. The proof needs only the all-state integer residual upper bound and a bound on the potential.
19:12:12  The complete verification at width 8 reproduced the upper numerator 2558569687040 with denominator 20971520000000. Added an explicit assertion of the reported numerator and described the physical coupling, stopping and initialization.
19:21:13  Re-executed the final script including its exact upper-numerator assertion. The output repeats the same 6,561 states and integer bound. Checked the rational value against its 17-digit decimal expression independently.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090619/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:04+08:00 to 2026-12-23T19:20:31+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
