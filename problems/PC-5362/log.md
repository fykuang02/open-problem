# PC-5362 working log · 24 December 2026, UTC+08

* 01:10–01:18. Checked the two problem sources and read #1595 and #1618. The bound on sums of norms over all distinct slices can lose a factor of the square root of the number of spectator locations. A matching argument for triples also loses a power when many terms share a site.
* 01:18–01:20. Inspected the pinned proof, especially slices.md. A different grouping keeps the charged endpoint distinct as the diameter varies. Group both commutators by their intersections with each finite interaction term. The suffix outside that term either has a unique coefficient or admits induction because the endpoint is still charged. This identifies a precise restriction on the other charges. To get little-o at the endpoint, separate a bounded prefix site by induction and test remote superpositions against an energy-filtered fixed observable.
* 01:21. Duality already gives a single square-summable envelope over all allowed interior locations. Its tail replaces the proposed additional filtering argument.
* 01:34–01:35. A review found the original double-intersection assertion incorrect when the two words overlap away from the interaction. Split overlapping and disjoint pairs by inclusion-exclusion. For the former use the full energy seminorm and factor local contractions into averages of unitaries. Strengthened the induction and added a partition test.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005362/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T01:35:25+08:00 to 2026-12-24T01:35:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
