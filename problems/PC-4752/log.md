# PC-4752 · work record

2026-12-24T19:03:26+08:00 — Retrieved the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004752/) and searched the index and GitHub. Listed solutions: 0. Search issue numbers: [].

2026-12-24T11:05:20.063+00:00 — For an individual lossless mode, intensity normalization must be differentiated. Use the reduced resolvent to separate contributions from above and below the eigenvalue. A sign example should survive arbitrary extensions with detuned sites. Work on a discrete Kerr chain rather than guessing the open-laser dynamics.

2026-12-24T11:09:31.371+00:00 — Test the signed reduced-resolvent coefficient for a detuned dimer with two random flanks. A positive derivative means larger inverse participation, hence narrower participation width. Check both branches with a centered nonlinear solver rather than a spectral truncation.

2026-12-24T11:09:40.310+00:00 — Corrected a test threshold. For the isolated dimer the squared cubic overlap is 1/25 and the slope magnitude is 4/(25 sqrt(5)), below the initial trial threshold 0.12. Use the analytic magnitude as the reference and check that the extended examples retain slopes larger than 0.06.

2026-12-24T11:09:40.852+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

## Independent check

At 2026-12-24T19:03:26+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-004752/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:18+08:00 to 2026-12-24T19:28:19+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
