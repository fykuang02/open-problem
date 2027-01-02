# PC-4271 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:39+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004271/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:22+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Checked the shell definition and the two exponents in the published analysis. Compared it with the attraction-based interpretation. I applied analytic diagonalization to the rescaled finite matrix and used block elimination for the exchange term, then derived a three-point continuation test to avoid inferring a derivative from a finite fit. Checked coefficients on a four-level block.

No same-card submission was found. Schmid et al. report the two fitted exponents. Kaneko and Imada compare the extended tails of the pair amplitude and the inferred attraction. I provide tests for whether such exponents can persist, separating shell averaging from a positive pair observable and exchange from other contributions of the same order.

## Verification

- 2027-01-02T15:39:34+08:00 · Study file modification time.
- 2027-01-02T15:52:25+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks the projected response and curvature bounds on a small auxiliary block, the singlet exchange coefficient and the precision thresholds for the two exponents.

**Scope.** The finite-volume argument requires an analytic branch. The explicit gap estimate assumes a simple projected ground state and can be conservative at large sizes. The fidelity test assumes a variance bound. No numerical CaCuO₂ ground state is computed and the observed exponent and its doping dependence remain unexplained.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004271/) · [Schmid et al.](https://arxiv.org/pdf/2303.06672) · [Kaneko and Imada](https://arxiv.org/pdf/2606.08181) · [Barbarino and Noferini, Theorem 1.1](https://arxiv.org/pdf/2211.15539)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
