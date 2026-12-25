# PC-7829 · work record

2026-12-24T19:55:51+08:00 — Retrieved the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007829/) and searched the index and GitHub. Listed solutions: 0. Search issue numbers: [].

2026-12-24T11:57:23.001+00:00 — The link to the journal PDF was unavailable here. Locate the corresponding public preprint. Try finite periodic stealth constraints together with a coupled pair interference condition, using actual slab positions rather than a weak continuum disorder model.

2026-12-24T12:00:48.003+00:00 — Read Klatt, Steinhardt and Torquato arXiv:2507.22377 including periodic stealth generation. Choose roots of a dominant cosine plus a lower harmonic polynomial so the first fifteen density amplitudes vanish identically. Decorate every center by the same two quarter-wave slabs and half-wave cavity. Test the finite open cut across a dense low-frequency mesh with small-angle polynomials and monitor all prefix norms.

2026-12-24T12:00:48.237+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

2026-12-24T12:01:14.499+00:00 — For the low band the computed maximum prefix Frobenius norm squared was below 2.292. Use the exact interaction picture at each mesh center to enclose the interpolation error by exp(2 times half spacing times 2.30 times 427). Assert the resulting whole-band threshold, allowing for the explicit numerical margins.

2026-12-24T12:01:14.743+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

## Independent check

At 2026-12-24T19:55:51+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-007829/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:52+08:00 to 2026-12-24T20:15:52+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
