# PC-14873 research log

* 2026-12-23 12:25:30 UTC · Reviewed the question, the list of recorded solutions and source-paper metadata. No prior solution is listed for this problem in the catalogue.
* 2026-12-23 12:30:05 UTC · Read Definition 1.8 and Theorems 1.10, 1.15, 1.18 in Hexagon 2611.00368v2. The annealed eigenvalue weighting differs from nearest selection. A local Householder rotation becomes inexpensive after truncating tiny Gaussian tails. Planned use of a truncated Voronoi cell to transfer nearest selection to the annealed measure.
* 2026-12-23 12:46:24 UTC · Combined low-rank local rotations with diagonal spectral averaging. In the complex central regime, a clipped cell insertion and Gaussian translation isolate a gap-weighting condition on the Brownian profile. Neither independence from gaps nor the full nearest law is assumed.
* 2026-12-23 12:48:10 UTC · Rechecked the local prior-issue list and proof scope. Repeated the script and matched output.txt. Selected actual commands, results and web heading excerpts are recorded in trace/events.jsonl with tool-session times.
* 2026-12-23 12:53:59 UTC · Final issue refresh revealed issue 5495 and its pinned proof by Qian and Yu. That public submission was posted at 12:30:44 UTC. The earlier 12:30:05 UTC note and 12:30:07 UTC output record the independently developed rotation and clipping calculation. The initial README file time is 12:31:17 UTC, after that posting. The inverse-variance scalar shift and the Voronoi transfer are overlapping results and will be credited to the public submission.
* 2026-12-23 12:55:37 UTC · Compared the full pinned proof of issue 5495. Added the citation and chronology, then extended joint rotations at distinct sites to obtain a strict survival-function inequality and an empirical intensity law for the nearest eigenvector. Truncated second moments imply the IPR bound, and a full-block rotation gives the normalized local maximum law.
* 2026-12-23 12:56:23 UTC · Theorem 1.15 also gives the annealed IPR expectation. Matching it with the clipped empirical moments controls their discarded remainder, which transfers by the clipped-cell inequality. This recovers the full subsequential normalized IPR law with the same tilted Brownian density as the intensity.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014873/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:00+08:00 to 2026-12-23T20:48:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
