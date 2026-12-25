# PC-13987 · work record

2026-12-24T18:42:43+08:00 — Retrieved the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013987/) and searched the index and GitHub. Listed solutions: 0. Search issue numbers: [].

2026-12-24T10:48:53.464+00:00 — Read Botzung et al., Eqs. (9)-(10) and Fig. 4. The time window is fixed, unlike the long-time plateau. Separate the local, cavity-free propagation from a bounded single-mode kernel and retain reinjection from vacuum.

2026-12-24T10:53:25.273+00:00 — A norm bound alone loses a square root of N at each endpoint. Keep the cavity-to-cavity propagator intact and bound the two local legs by column sums. Check the exact two-insertion formula through an auxiliary triangular matrix, then compare the first injection term with a full small Liouvillian.

2026-12-24T10:53:25.921+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

## Independent check

At 2026-12-24T18:42:43+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-013987/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:46+08:00 to 2026-12-24T19:00:46+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
