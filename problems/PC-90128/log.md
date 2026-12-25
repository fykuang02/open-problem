# PC-90128 research log

* 2026-12-23 11:38–11:40 UTC · Inspected the catalogue, contributions and initial papers. Issues 2039 and 5185 discuss narrow windows and upper bounds.
* 2026-12-23 11:43:19 UTC · Compared the published 5185 shell recurrence and the operator construction of 2039. Instead of total radius, apply a spin lowering operator at x to a candidate eigenvector. This gives a recurrence with a fixed unbounded coefficient and an error bounded locally by the occupation amplitude. A weighted normal-operator commutator can upgrade the factorial norm bound to a square-root factorial.
* 2026-12-23 11:47:25 UTC · Proved a local lower bound on each pair of consecutive rungs using a weighted recurrence for the spin-lowered eigenvector. The script verified commutators and coefficients. The sign of the return mass remains open.
* 2026-12-23 12:03:33 UTC · Retained the neighboring-particle conditional probabilities in the Carleman error. Variable weights now force an exponential lower bound if these conditional probabilities are summable and a quantitative clustering cost for faster tails.
* 2026-12-23 12:05:54 UTC · Reviewed scope and reproduced check.py. Selected command results and web heading excerpts, with times from the tool session, are recorded in trace/events.jsonl. The research chronology may overlap this extract.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090128/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:07:54+08:00 to 2026-12-23T20:07:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
