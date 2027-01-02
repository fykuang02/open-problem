# PC-8997 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T13:33:55+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008997/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T13:44:01+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared active nucleation, wall reorientation and contact-current studies. Projected a conserved sheet exchange onto the exterior harmonic potential. Derived the wall gradient by wedge separation and checked the sign on a hemisphere. Compared the resulting action to its bulk counterpart and separated adsorption from nucleation.

No same-problem issue was found. Starting from the distinction between active tensions in Langford and Omar, the role of contact currents in Zhao et al. and the classical mixed wedge exponent, I project wall exchange and gas noise onto cap mass. This gives a criterion distinguishing a change of exponent from a prefactor change and from asymptotically negligible transport.

## Verification

- 2027-01-02T13:41:47+08:00 · Study file modification time.
- 2027-01-02T13:45:21+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy solves the exact hemispherical radius relation and integrates its finite-strip barrier at three supersaturations. It compares the normalized integral for three angles with the asymptotic coefficient.

**Scope.** Conditional sharp-interface result. Shape relaxation, the excess current, noise, supersaturation law and adsorption require independent testing. Neither the absolute onset density nor the realized exponent of a particular active Brownian wall is determined.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008997/) · [Langford and Omar](https://arxiv.org/pdf/2407.06462) · [Zhao et al.](https://arxiv.org/abs/2405.20651) · [Das and Chelakkot](https://arxiv.org/abs/2503.15476) · [Gelderblom et al.](https://arxiv.org/abs/1111.6752)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
