# PC-3255 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T13:33:52+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003255/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T13:44:01+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I examined the KHGPS parameter and micromechanics literature. I expanded the relaxed energy in its kinetic metric and imposed stationarity after recovering the quartic axes. To avoid evaluating a predictor solely on fitted curvatures I derived an independent dynamical excess-count test. I separated resonant rank and trace errors and tested the bounds numerically. Distinguished the cubic tangent restriction from the quartic curvature correction during review.

I found no same-problem issue in the search. Suda, Lerner and Bouchbinder study micromechanical observables of a given model. I use the relaxed fourth tensor to identify axes, test common-field compatibility and bound the change in excess counts caused by omitted coordinates, including resonances.

## Verification

- 2027-01-02T13:45:03+08:00 · Study file modification time.
- 2027-01-02T13:45:21+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy recovers parameters from rotated synthetic tensors, rejects the common-field hypothesis for a perturbed chain and compares the full spectrum with 400 Schur-complement counts and bounds. An exact rational two-coordinate example checks both derivative identities.

**Scope.** Conditional on the selected probes, derivative structure and measured bath weights. This is a synthetic validation, with no liquid calibration, universal probe choice or direct localization inference.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003255/) · [Lerner and Bouchbinder](https://arxiv.org/abs/2108.13859) · [Suda et al.](https://arxiv.org/abs/2607.23603) · [Pettinari et al.](https://arxiv.org/abs/2611.27564) · [Robeva](https://epubs.siam.org/doi/10.1137/140989340)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
