# PC-3257 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:54+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003257/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:04+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the onset criterion with the earlier submission and the concern over pair tables. I separated the two proposed jumps at a fixed configuration, retained the contact-shell factorial moments, and explored the sign by Gaussian sampling. I then projected two bivariate functions to degree two and bounded the omitted part by its norm. I tested the envelope and the dimension dependence by quadrature.

[Qingyun Qian, #14053](https://github.com/OpenRSI-Foundation/physics-commons/issues/14053) discusses the reversible current identity and pair restoration. I use the initial derivative but do not rely on the attribution questioned in the [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/14053#issuecomment-8211017165). A two-proposal void expansion and Gaussian projection make the instantaneous matched-intensity subtraction exact to second order.

## Verification

- 2027-01-02T08:39:20+08:00 · Study file modification time.
- 2027-01-02T08:50:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script checks the Hermite coefficient ranges, maximizes the angular envelope and evaluates the dilute cap integrals with two quadrature spacings in twelve dimensions.

**Scope.** The independent neighbourhood is an instantaneous control. No quantitative shift of the minimum-slope crossover at cage times or proof of a density plateau is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003257/) · [Charbonneau et al., §III A](https://arxiv.org/pdf/2111.13749) · [Qian, fixed manuscript](https://github.com/QingyunQian/OpenProblemHunter/blob/58db0be04246cd07ee0c9944ff798b74a778cf6f/problems/soft-matter/PC-003257-hard-sphere-nonfickian-onset/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
