# PC-3900 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:18+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003900/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the radius comparison and #18680, constructed a moving average of centered gamma noise, and checked the large-order cumulants to distinguish an exact marginal law from its spatial averages. I fitted the two dimensionless parameters and compared quadrature resolutions.

Qingyun Qian's #18680 sums gamma weights. Here local free energies share spatial noise. The full cumulant sequence excludes every exact log-gamma shape after averaging and predicts correlations between displaced cavity centers.

## Verification

- 2027-01-02T03:42:51+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Offline radial integration fits the two central skewnesses at two resolutions and checks normalization, higher moments and covariance areas.

**Scope.** This is a two-state mechanism. The fitted inputs give no independent evidence of validity in the microscopic liquid or universality in other models.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003900/) · [Guiselin, Tarjus and Berthier](https://arxiv.org/pdf/2201.10183) · [Qingyun Qian, #18680](https://github.com/OpenRSI-Foundation/physics-commons/issues/18680)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
