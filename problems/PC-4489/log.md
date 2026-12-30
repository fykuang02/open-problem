# PC-4489 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones only.

2026-12-30T00:45:50+08:00 · Retrieved the problem and checked open and closed issue results. No earlier same-problem submission was found for PC-4489.

2026-12-30 00:47–00:48 +08:00 · Compared the fixed-density perturbative expression and the repeated-exchange log with the medium-constraint discussion. The equal-mass shell calculation separated two collision classes by whether the two middle pairs coincide. Counting the terms with one direct down pair isolated the part odd under interspecies sign reversal.

2026-12-30 00:48 +08:00 · Matched the zero-direct-collision count against Eq. (9) and kept the many-body interpretation conditional.

2026-12-30T00:49:22+08:00 · Ran check.py and saved check_output.txt. The script counts ordered collisions, integrates the momentum kernels and compares two limiting normalizations. It does not test finite-density EFT matching.

## Reproduction record

- 2026-12-30T00:58:18+08:00 · Checked open and closed Physics Commons issues for PC-4489. No earlier submission on this problem was identified.
- 2026-12-29T17:00:53.888008+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `4de358e7c08c27174976dccc62b42218085197c644e4e63ff939e6557b530c95`
- Saved output SHA-256 `e1b7d3251a3a4bc2c92e568f90ae1275f11072b58dd1cb291b96935fbf43c567`


## Revision after [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14005#issuecomment-8208410012)

2026-12-30T17:56:40+08:00 · Read [Wang and Tan v2, pp. 3–5](https://arxiv.org/pdf/2103.13869v2#page=5), especially Eqs. (10)–(12) and (33)–(36). Expanded the indexed sum at equal masses and compared each monomial with the collision calculation. The script passed all three comparisons at 45 decimal digits of working precision. Narrowed the claim to the conditional canonical application and two-density subtraction. Revision supported by OpenAI Codex.
