# PC-3654 research log

* 2026-12-23 20:03:14 UTC. #722 gives a digit algorithm for individual words and a five-point revival. I will count all irreducible resonances by passing to a function field and tracking the rank of digit-descent constraints. A rank-preserving step allows at most one relative digit pattern when the column matroid is connected. This should give a polylogarithmic shape bound. For repeated qubit probes the diamond Newton polygon rules out every three- and four-term resonance.

* 2026-12-23 20:04:25 UTC. Brute enumeration gave precisely 42 five-term supports on an 8 by 7 rectangle, the count of translated dyadic crosses. Use a logarithmic derivative in the function field. With three active parity classes the only regular ratios of distinct nonzero derivative weights are the two axis binomials. With four classes project away the repeated one and halve the new support, obtaining disjoint perpendicular neighboring pairs. A minimal-counterexample descent should exclude the latter.

* 2026-12-23 20:05:51 UTC. Strengthened the finite comparison to equality of the whole set of 42 detected five-point supports and all translated dyadic crosses that fit in the rectangle. Rechecked the logarithmic derivative in characteristic two and the bounded-degree implementation of the field decomposition.

[Tool excerpts](trace/events.jsonl) give UTC times, selected searches, file operations and offline checks. Only source URLs from search outputs are included there.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003654/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:50+08:00 to 2026-12-24T04:09:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
