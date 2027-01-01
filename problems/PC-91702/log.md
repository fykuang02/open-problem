# PC-91702 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:54+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17960) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:37+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

2027-01-02 UTC+8. At 00:29–00:34 read the card and the three cited boundary papers. The high-temperature path method was already known, so the calculation focused on finite-size corrections and fluctuations. At 00:36–00:37 wrote the comparison, corner expansion and CLT. At 00:37:55 ran python -B check.py, obtaining D₂ = −1.94942746 and −6.85039477 at β = 0.15 and 0.8 for the fixed sample. All checks passed.

Starting from the Gaussian interpolation and existing high-temperature disagreement estimates, obtain the rim and corner coefficients, a surface central limit law and a temperature-unrestricted lower variance bound. The nonbacktracking path criterion itself was previously known.

## Verification

- 2027-01-02T00:37:36+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script checks the interpolation and Hessian on the 2 × 2 × 2 cube by exact enumeration of spins, numerical quadrature and a finite difference, and the rim counts for lengths 1–25.

**Scope.** Convergence for all fixed positive temperatures, in particular the low-temperature regime beyond the path criterion.

## Sources

[Xiaotian Li, proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17960) · [Wang, Zhu and Chueng](https://arxiv.org/pdf/2607.18326v1#page=17) · [Chueng, Wang and Zhu](https://arxiv.org/pdf/2608.24261#page=21) · [Wang, Zhu and Chueng](https://arxiv.org/pdf/2609.20266)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
