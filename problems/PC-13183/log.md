# PC-13183 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:26:54+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013183/) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:42+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the updated question with the phase-tree and erasure definitions in v2. Constructed cuts in the lifted coordinate and separated the cost of isolating free regions from the cost of connecting a monochromatic layer. Verified the finite geometry and exponent with Python.

Challenge #7658 updated the source to v2. In contrast to the low-temperature single-interface estimate in Proposition 2.10, I prove exponential multiplicity at explicit ordered parameters by isolating free regions and constructing random monochromatic separators.

## Verification

- 2027-01-02T01:30:37+08:00 · Study file modification time.
- 2027-01-02T01:41:13+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checked 505 tilted geometries including seams, edge contacts, bond counts and the exponent 0.918 at the ordered example.

**Scope.** This obstructs the single-interface reduction. Erasure in v2 can still choose the middle component. Its local gradient law and Gaussian limit at these temperatures remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013183/) · [Laslier and Lubetzky, v2, §§2 and 6.6](https://arxiv.org/html/2611.16943v2) · [Challenge #7658](https://github.com/OpenRSI-Foundation/physics-commons/issues/7658) · [Beffara and Duminil-Copin, square-lattice threshold](https://arxiv.org/abs/1006.5073)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
