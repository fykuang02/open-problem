# PC-8325 research log

* 2026-12-23 19:54:26 UTC. Read #3882, especially Section 5 on modular orbits. Let p=q2+q3 and h=q3+q4. Replace W and V by separately modularly rotated X and Y. The product X Y X† Y† has the right orbit with possibly negative weights. After time averaging, its real deficit should be half the positive norm of [X,Y]. Spatial averaging removes the remaining two-point terms by thermal clustering. This may cover every weight including the adjacent half split.

* 2026-12-23 19:55:06 UTC. For space-time windows growing arbitrarily slowly, compare positive commutator windows by an analytic family multiplying both dressing exponents by the same complex parameter. Imaginary parameter shifts translate real time. Three-lines interpolation gives all subunit powers asymptotically. One more three-lines step should recover mean-square raw signals from the positive commutator bound.

* 2026-12-23 19:56:13 UTC. The independent dense thermal trace check initially caught the sign of the imaginary displacement. The second exponent is q2 minus the displacement, so the correct displacement is q2-(p-h)/2. After correction all twenty tests passed. The averaging criterion permits slowly diverging windows but leaves pointwise thin-ray behavior open.

[Tool excerpts](trace/events.jsonl) give UTC times, selected searches, file operations and offline checks. Only source URLs from search outputs are included there.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008325/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:50+08:00 to 2026-12-24T04:09:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
