# PC-12326 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:16+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012326/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I separated the real and complex claims of the source and checked its volume restriction and (12.8)–(12.17). A sharp cutoff loses too much spectral accuracy. A slowly varying cutoff with a moment tail bound allows widening while preserving a small diagonal. I checked that the rank count uses cutoffs of a common orthonormal family.

I use the complex symmetry class discussed in #8368. Theorem 1.4 of the preprint restricts the complex comparison volume from above. I use its intermediate projection estimates on overlapping squares, a moment-controlled commutator and a rank count for nonorthogonal quasimodes to remove that volume ceiling for moment lengths.

## Verification

- 2027-01-02T03:50:10+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks 16 complex widening, residual and cutoff inequalities and 100 choices of moment order. These tests do not check the random matrix input.

**Scope.** The input preprint has not been independently verified here. There is no matching upper bound or localization proof. The conclusion needs tail control and does not follow for a half-mass radius alone or an envelope with arbitrary prefactor.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012326/) · [Fan, Lai, Yang and Yin, Theorems 1.4–1.5](https://hexagonmath.org/pdf/2612.02012v2#page=7) · [Section 12.2](https://hexagonmath.org/pdf/2612.02012v2#page=206) · [Symmetry-class discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/8368)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
