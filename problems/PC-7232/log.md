# Research log for PC-7232

- 2026-12-24 13:55:47 UTC  Read the question, source material and public issue searches. No prior solution found in the contribution index or issue matches. Use a Koszul resolution on t-1, s-1 and a cyclic fusion order. Test the exchange by long east, north and west movers. A null mutual form should be an ordinary coboundary. The obstruction to making its homotopy antisymmetric is a residual skew matrix on the excitation module, whose constant diagonal is two-torsion and is measured by a junction.

- 2026-12-24 13:57:09 UTC  For the standard block let d=(t-1,s-1,n), C its three Koszul relations, P the negative degree-zero braiding. From C* P C=0 recover P C=d* L. If the first component of L has zero augmentation then L is a row times C. This gives the required ordinary coboundary with no division by two. Skew symmetry leaves d* R d with R skew. The constant diagonal of R is measured by the long-arm exchange; its vanishing writes R as a difference with its adjoint.

- 2026-12-24 14:01:48 UTC  Completed the cyclic and rectangular constructions. The exact Laurent checks passed. The conclusion is for quasi-isomorphisms and antisymmetric homotopies, with no assertion of circuit equivalence.

## Independent check

At 2026-12-24T21:49:21+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-007232/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T22:15:24+08:00 to 2026-12-24T22:15:24+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
