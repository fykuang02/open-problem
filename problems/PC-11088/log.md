# PC-11088 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:27:46+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011088/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:45+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Checked the distinction between current and initial projections in the sheared gap equations. Integrated in the initial gap and first Gaussian projection. Reorganized the transverse response as a causal operator and bounded its inverse at late times, before checking the two formulas separately.

I found no earlier same-problem issue. Starting from the equations of Agoritsas, Maimbourg and Zamponi, I eliminate the instantaneous gap stiffness in favor of a combined response, distinguish the advected and initial shear projections, and propagate two-time kernel convergence through the nonstationary transverse equation.

## Verification

- 2027-01-02T11:35:11+08:00 · Study file modification time.
- 2027-01-02T11:40:55+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Gaussian quadrature compares the current virial with a discrete history identity for an exponential gap potential. A nonstationary exponential memory with colored and thermal noise tests the diffusion formula using its covariance ODE.

**Scope.** Conditional theorem. The smooth gap identities require regularity, and the hard problem requires a compatible regularization limit. I have not proved that the nonlinear hard-sphere dynamics reaches the kernel regime beyond yield. The numerical checks use test models.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011088/) · [Mean-field stability map](https://doi.org/10.1103/PhysRevE.100.032140) · [Agoritsas et al., equations 41 and 46–49](https://arxiv.org/pdf/1903.12572) · [Quasistatic comparison](https://arxiv.org/abs/2009.08944) · [Manacorda et al.](https://arxiv.org/abs/2002.09216) · [Half-plane Paley–Wiener theorem](https://arxiv.org/pdf/2401.16091)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
