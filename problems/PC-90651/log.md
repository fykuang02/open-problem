# PC-90651 research log

* 2026-12-23 11:38–11:40 UTC · Inspected the catalogue, contributions and initial papers. No accepted result for this identifier appeared in the catalogue.
* 2026-12-23 11:40:11 UTC · A canonical removal cost adds to the mass in the local annihilation inequality. A uniform buffer just below the vacuum threshold then excludes a positive removal gap by a conflicting creation test. For the density use Aizenman-Wehr conditional energies and a finite-range approximation of the martingale field, relying on local occupation bounds.
* 2026-12-23 11:42:03 UTC · Finished the two-patch quantitative bound, C1 rounding in the infinite-Fock model and a strictly improving reset trial for every small positive chemical-potential increment. Did not infer a second derivative or insulating correlations.
* 2026-12-23 11:59:31 UTC · Found a stronger gap rate by tuning the isolated one-body Dirichlet energy of a fixed low-field core behind a high-field annulus. The removal inequality also bounds the whole inner density after multiplication by its square root, with no per-site approximation.
* 2026-12-23 12:03:54 UTC · The stronger almost sure stretched log-gap bound and quantitative no-plateau estimate now replace the first rate. The finite script checks the width under tuning and coercive trial inequality.
* 2026-12-23 12:05:39 UTC · Reviewed scope and reproduced check.py. Selected command results and web heading excerpts, with times from the tool session, are recorded in trace/events.jsonl. The research chronology may overlap this extract.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090651/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:50+08:00 to 2026-12-23T20:02:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
