# PC-8671 · Work log

23 December 2026, UTC+08. Codex research session. These notes record activity separately from the timestamped tool extract.

* 16:22–16:26. Filtered the founding catalog and accepted results using Python. Queried issue titles and bodies via the GitHub search API for both problem labels, including closed issues. No matching submission appeared. The founding page specifies expert review. Read Li on the centered flux annulus and the Berezin–Li–Yau abstract. The target here is a nonseparable class with several holes.
* 2026-12-23 08:42:00 UTC · Investigated the flux-independent layer majorant at its half-integer jumps. Compared the normalized disk deficit with the smaller of area and boundary estimates for holes, before proving the estimate by rational bounds.
* 2026-12-23 08:43:38 UTC · The first angular proposal at order zero exceeded the rational lower bound on pi/2. Clamped each proposal to this endpoint. Certified inverse-action events through K = 128 and checked the analytic tail inequalities.
* 2026-12-23 09:00:47 UTC · Audited the convex hinge bound, the magnetic gauge on the separated pieces, and the inclusive threshold convention. Reproduced the rational finite-range certificate.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008671/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:56+08:00 to 2026-12-23T16:57:57+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
