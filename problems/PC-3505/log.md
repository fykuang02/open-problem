# PC-3505 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:34:55+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003505/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:17+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared active string and coupled-order models. Eliminating the screened fluid reduced the angular threshold to a one-variable maximum. Its small-polarization expansion separated the stress gain from the stiffness gain. For the defect calculation, lifting the director on slices forced a sign crossing. Minimization over the local turning rate bounded the energy of paths escaping out of the real subspace. Numerical action ratios at polarization 0.0125 were within 0.1% of their two predicted limits.

Vafa and Doostmohammadi study locking and confining strings. Dinelli, Dumoulin and Kruse report facilitated instability in a related system. I obtain a sign criterion for the friction shift and a finite-wave boundary, and bound the large-separation cost from both sides with both amplitudes and angles free. I found no prior same-problem issue.

## Verification

- 2027-01-02T12:41:30+08:00 · Study file modification time.
- 2027-01-02T12:42:59+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy differentiates the four real field components, tests a finite-wave instability missed by the long-wave criterion and checks both signs of the screening shift. Quadrature compares upper and lower planar string actions to the ordinary and tricritical coefficients.

**Scope.** Specified deterministic continuum closure with equal transport velocities and no flow alignment. The small-data basin need not be size independent. The static isolated-pair cost excludes additional defects and does not imply dynamical binding or persistence at nonzero stochastic noise.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003505/) · [Venkatesh et al.](https://arxiv.org/abs/2506.05931) · [Aprile et al.](https://arxiv.org/abs/2607.07656) · [Vafa and Doostmohammadi](https://arxiv.org/pdf/2501.04769) · [Canevari et al.](https://arxiv.org/pdf/2208.01586) · [Dinelli, Dumoulin and Kruse](https://arxiv.org/pdf/2601.18307)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
