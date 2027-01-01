# PC-91703 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:27+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17961) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:24+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the pinned proof and compared its regressor rank with the available phase-space dimension. Conditioning on two marker coordinates raised the rank. A common unknown offset added an intercept, including at one mode. Replacing vacuum seeds by shifted vacua kept the quadratic phase after a known translation. I checked that the markers need scale only linearly in the parameter range and moved the memory comparison after approximation to avoid amplifying the cutoff errors. The earlier analytic estimate is used as an explicit dependency.

[Denis Titov, #18140](https://github.com/OpenRSI-Foundation/physics-commons/issues/18140) gives the negative answer with a necessary size m on centered inputs. I use his weighted extension argument and encode both marker quadratures, adding a regression intercept in the displaced case. Thermal seeds handle the positive-occupation question in Rubin’s discussion. The cutoff order also permits a quantitative memory bound.

## Verification

- 2027-01-02T06:46:39+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks 135 finite models and 405 quadrature variances, including thermal floors, classical noise, phase transformation, matrix rank and energy. Exact fractions check recursion exponents. No numerical test certifies the extension inequality.

**Scope.** The analytic input of #18140 is under review. The necessary block sizes are not shown sufficient. The memory exponent concerns fixed depth and fresh inputs, with only the indicated register and classical history linking rounds.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17961) · [Denis Titov, fixed proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/0ab2ca16584e416f2f16e44908ba6b970e854200/pc-91703/proof.md) · [Rubin, Question 5.3 and Theorem 2.11](https://arxiv.org/pdf/2611.13428v4#page=27) · [Bourgain and Demeter, Theorem 1.1](https://arxiv.org/pdf/1604.06032v5)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
