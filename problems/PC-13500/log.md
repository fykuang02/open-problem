# PC-13500 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:10+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013500/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:37+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the gated image law and the earlier drop-versus-stripe comparison. I integrated the angular translation bound before optimizing over perimeter. Independently I used the disk overlap derivative to retain the same core convention, evaluated the square-root correction and compared the optimized gain with two quadratures. I converted the bounds into density costs after specifying the quadratic bulk ansatz.

No same-card issue was found. I use the gate mechanism of Spivak and Kivelson and the dilute-disk comparison of Ng and Vanderbilt. I add a uniform shape bound with explicit constants in the same finite-gate convention as the disk calculation. This conditional window is distinct from the more general constraint of Joy and Skinner.

## Verification

- 2027-01-02T07:34:13+08:00 · Study file modification time.
- 2027-01-02T07:41:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Two real-space quadratures test the isolated disk expression at five dimensionless tensions, compare it to both bounds and bracket the nominal width.

**Scope.** This does not calculate the microscopic tension, contrast or transition density. Its quantitative bounds assume an isotropic residual line tension and the specified two-phase model.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013500/) · [Spivak and Kivelson, gate](https://arxiv.org/abs/cond-mat/0310712) · [Review](https://arxiv.org/abs/cond-mat/0510422) · [Ng and Vanderbilt](https://arxiv.org/pdf/cond-mat/9503061) · [Muratov and Simon](https://arxiv.org/abs/1808.09109) · [Joy and Skinner](https://arxiv.org/abs/2309.03961)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
