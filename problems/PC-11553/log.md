# Research log for PC-11553

- 2026-12-24 11:05:56 UTC  Read the problem page, contribution index and issue matches. No prior solution to this problem found. Overlapping creators make a disjoint bond coloring insufficient. Test when an additive local counting operator exists, then use a generating state and the MPS tangent relation to turn the remaining terms into separately annihilating local terms.

- 2026-12-24 11:15:18 UTC  The broader finite-range formulation admits separated dimer creators with chiral motion. The one-dimer diagonal dispersion then has nonzero derivative at the tower momentum. A common-eigenvector group with a strictly bounded propagation radius at all times must have zero derivative there. This gives an obstruction even after a bounded-depth unitary relabeling. The construction uses its own short-range cancellation rule, so the narrower tensor equations of the nearest-neighbor paper must be distinguished.

- 2026-12-24 11:16:31 UTC  The concrete two-site family in Eqs. (84), (87) and (94) of arXiv:2002.11725 permits a positive answer. Take out the arbitrary bond matrices on the orthogonal three-dimensional complement. Every minus site freezes in the remaining generator. Active segments are diagonal-boundary XXZ chains, with the induced one-body field determined by the active coordination. Include this original family and check the staggered leakage cancellation explicitly.

- 2026-12-24 11:17:29 UTC  Direct MPS checks at L=6,8 passed all levels. The active bond is the XXZ bond with the specified one-body terms. Independent dimer enumeration through four particles on a 13-site ring confirmed cancellation and the nonzero slope. The no-go proof uses compact propagation for each group and does not exclude an integrable group.

## Independent check

At 2026-12-24T19:03:25+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-011553/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:28:10+08:00 to 2026-12-24T19:28:10+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
