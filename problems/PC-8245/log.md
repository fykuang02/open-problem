# PC-8245 · Work log

23 December 2026, UTC+08. Codex research session. These notes record activity separately from the timestamped tool extract.

* 16:22–16:26. Filtered the founding catalog and accepted results using Python. Queried issue titles and bodies via the GitHub search API for both problem labels, including closed issues. No matching submission appeared. The founding page specifies expert review. Selected a two-frequency curvature-radius model with unknown relative phase. Started checking the heat invariants needed to recover phase information.
* 2026-12-23 08:32:27 UTC · Expanded the rotation-invariant monomials, identified two independent phase slopes and used exact arithmetic to check the first phase degrees, secants and four-column matrices. The general proof is analytic.
* 2026-12-23 09:00:47 UTC · Reviewed the disappearance of the weaker amplitude and rechecked the near-disk noncoincidence assumption in Vig, §3.4, p. 21. Used this direct statement in the final text. Reproduced the stored checks.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008245/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:56+08:00 to 2026-12-23T16:57:56+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
