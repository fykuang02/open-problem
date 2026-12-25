# Research log for PC-10962

- 2026-12-24 11:58:22 UTC  Read the problem, references and public contribution search. No earlier matching submission found. Start with the half-filled dimer product manifold, which gives a site MPS with alternating bond ranks. The interaction generates a nonlinear twist, while interdimer hopping is orthogonal to the tangent space. Derive the return map, its stability and the leading quantum loss directly from the drive.

- 2026-12-24 12:07:15 UTC  With the source convention F=P D, the perfect squared drive is the diagonal phase of an integer local defect count. Its two local excitation gaps are 2 lambda for a reversed dimer and 3 lambda for empty/full neighbors. A fourth-order local normal form can suppress changes of defect density. Resonant terms commute with the staggered magnetization on each locally perfect patch, which gives an additional density factor in the order loss.

- 2026-12-24 12:07:40 UTC  Both drive orderings pass the small-coupling test on eight sites, including the 3 lambda resonance. The projected return at V=0.1, lambda=Delta=0.7 has trace approximately 0.43938 and an elliptic point away from the perfect pole. The period-two normal form gives a lower bound on the order lifetime without extrapolating the projected portrait.

## Independent check

At 2026-12-24T19:56:23+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-010962/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:42+08:00 to 2026-12-24T20:15:43+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
