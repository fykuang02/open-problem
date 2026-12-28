# PC-91105 research record

2026-12-28 UTC. Selected public technical milestones.

- 14:37–14:38. Read the problem card and accepted assessment, [#9729](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729) and [#10304](https://github.com/OpenRSI-Foundation/physics-commons/issues/10304), including the latter's scalar factorization. Searched for related switch results on the harmonic chain and checked the [self-consistent bath paper](https://arxiv.org/abs/math-ph/0307035). No exhaustive priority claim.
- 14:38–14:39. Derived the normalized signed difference and fixed-friction derivative. A floating point grid indicated that the derivative test alone does not cover small second-neighbor springs. Split the parameter domain and implemented exact interval enclosures.
- 14:39–14:40. Certified the two comparison boxes, a right endpoint and the derivative sign. Added limiting tests at $t=5/2$. Compared the closed response to angular averages. A 2,048 point diagnostic was underresolved at small friction. The 32,768 point run agreed at the tested points. No quadrature enters the proof.
- 14:40–14:41. Verified friction reentrance at $\kappa=a=1$, $b=51/50$ by enclosing the implicit root directly. Ran `python -B -I -X utf8 check.py` at 14:41:06 and saved [the output](check_output.txt).
- 14:41–14:42. Documented the scalar branch, exact comparison, monotonicity and the weak-friction expansion. The all-word optimality statement is explicitly conditional on the preceding proof.
- 14:57:30. Replayed the isolated checker and confirmed the saved output byte for byte after newline normalization.
