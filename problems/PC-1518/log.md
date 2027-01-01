# PC-1518 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:24+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001518/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:24+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I resumed the unpublished shell-response calculation from the preceding research pass. I checked the unlabelled factorials, justified differentiating the ratio by a positive denominator regularization and kept the far endpoint explicit. I integrated the marginal envelope and derived a second test by optimizing over exterior linear statistics. I compared the response against directly differentiated finite-sum posteriors for two radial laws.

The all-state identifier search found no matching issue. Beyond the comparison of structural lengths in [Sausset and Levine](https://arxiv.org/abs/1103.2977), this gives a finite-volume disintegration formula with the moving-domain term, explicit amplitude and terminal conditions, and a computable lower test from bulk data.

## Verification

- 2027-01-02T06:44:33+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Uniform canonical gas and two-component radial mixture at four radii each, including the analytic uniform variance, finite-difference loss and a direct annular projection check.

**Scope.** No low-temperature estimate for either diagnostic is proved in the interacting liquid. Saturation needs a controlled terminal remainder. The crossover uses a specified cell overlap and fixed threshold.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001518/) · [Sausset and Levine](https://arxiv.org/abs/1103.2977) · [Yaida et al.](https://arxiv.org/abs/1511.03573) · [Sausset, Tarjus and Viot](https://arxiv.org/abs/0903.0745)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
