# PC-8342 · work record

2026-12-24T18:44:29+08:00 — Retrieved the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/) and searched the index and GitHub. Listed solutions: 0. Search issue numbers: [].

2026-12-24T10:48:53.460+00:00 — Read the correlator and dressed-SWAP restriction in Claeys et al. Test explicit unrestricted dual-unitary Clifford gates before generalizing. Keep the measurement normalization fixed and compare to the shifted SWAP path.

2026-12-24T10:50:44.433+00:00 — Two noncoincident Bell replacements suffice in four layers. A support search located a split at column 2, reflections in columns 3 and 4 and a merge at 5. Use SWAP after CNOT for both. Test this path by propagating a nine-site physical matrix as well as Pauli labels in space. For the variable-width bound test a simpler fan-out family with the first bit retained.

2026-12-24T10:51:01.172+00:00 — The first test incorrectly identified encounter order with initial wire order for four wires. Other pairs also swap in parallel. Retain the time-of-crossing labels, check Hamming weight and test every prefix-suffix pairing directly.

2026-12-24T10:51:01.398+00:00 — Ran python -I -B -X utf8 check.py. The saved [output](output.txt) is a local consistency test. No official checking program is supplied.

## Independent check

At 2026-12-24T18:44:29+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:47+08:00 to 2026-12-24T19:00:47+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
