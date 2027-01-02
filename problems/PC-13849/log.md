# PC-13849 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T13:33:52+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013849/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T13:44:01+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the reported viscosity and strain protocols and their preparation dependence. Integrated the weighted resistance model in strain, separated turnover from passage and calculated local exponents. Tested Weibull shapes below, at and above the age-shift boundary and checked the derivative identity by finite differences.

No same-problem issue was found. Bhaumik et al. report viscosity turnover, strand rupture, failure at a near-fixed strain and preparation sensitivity. I derive separate stress curves from weighted strand survival, exhibiting an age-shift reversal and a consistency constraint on independently measured local exponents.

## Verification

- 2027-01-02T13:39:14+08:00 · Study file modification time.
- 2027-01-02T13:45:21+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy integrates the survival law, verifies a viscosity maximum around the predicted time, tests both signs of the age exponent and checks the exact derivative constraint for three thickening exponents.

**Scope.** A constitutive prediction before fluidization. No fit or microscopic determination of the exponents is claimed. Survival laws, resistance calibration and homogeneous loading require independent tests.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013849/) · [Bhaumik et al., Figs. 4–5](https://arxiv.org/pdf/2408.07051) · [Creep review](https://arxiv.org/abs/2011.06921)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
