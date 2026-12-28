# PC-91179 research record

28 December 2026, UTC. Edited source and verification notes.

- 09:23–09:40. Consulted the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091179/), [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10627), [proof](https://github.com/DelicateNorman/dark-disk-interface/blob/273010194565097701b7934ced8d058880082e1c/proof.md) and the [oscillation theorem](https://arxiv.org/abs/math/0308159). The proposal treats layers, shortest-visible arrangements and a local result for disk arrays. No claim of a general improvement for all films.
- 10:42–10:47. Used sign changes of real projections of a complex slice harmonic. Treated the shear by modulation. Constant speed alone leaves reversals possible, which the spectral second moment rules out at equality. For several arcs, the first missing rows give equal power sums at the two endpoint sets. Checked against the included-results index and public issue search.
- 10:47. Ran `python -B -I -X utf8 check.py` with Python 3.14 standard library. Midpoint quadrature on the primitive example reduced the diagonal error by a factor of about 16 on quadrupling resolution. The four skew examples tested the endpoint sums and positive lower bound on the deficit relative to the selected mode. See [output](check_output.txt). The vanishing coefficients in Section 5 follow by integration.
