# PC-4064 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:34:51+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004064/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the depth and uniformity assumptions in #4236 with the corrected problem. Split the kernels into scaled triangular kernels, bounded the global budget with a stratified trial, and used it to estimate local pair costs. Replaced the global estimate in the DLR problem by a conditional uniform trial. Checked the logarithmic Jacobian and background separately. In the finite power estimate I retained the number fluctuation term in the shell bound, then controlled the maximum local one-particle potential using a trial interval on the longer side of the box. Next I tested power-weighted moves into the longer side and used the cancellation at half the complementary exponent to strengthen the depth condition again. The first quadrature at s = 0.9 truncated the slow tail too early. Extending the transformed interval from 300 to 640 in both directions restored agreement at the original tolerance.

[Yaoyao Qian (H-Freax), #4236](https://github.com/OpenRSI-Foundation/physics-commons/issues/4236) treats macroscopic hard-wall depth and uniform local moment or energy classes. A global interval-energy budget reaches submacroscopic depths and a conditional trial with a one-sided kernel cancellation reaches below square-root depth for positive powers on an interval. Conditioning on the exterior and count removes the need for uniform local singular-energy estimates.

## Verification

- 2027-01-02T10:46:47+08:00 · Study file modification time.
- 2027-01-02T10:46:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script tests kernel splitting, the self-energy constant, paired stretches the summable shell bound, the power exponents and the cancellation integrals on finite examples. The infinite-volume argument is analytic.

**Scope.** No conclusion for all diverging depths, the two-dimensional problem, additional confining potentials or arbitrary nonregular specifications.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004064/) · [Yaoyao Qian (H-Freax), #4236](https://github.com/OpenRSI-Foundation/physics-commons/issues/4236) · [Dereudre and Vasseur](https://arxiv.org/abs/2104.09408) · [Dereudre, Hardy, Leblé and Maïda](https://arxiv.org/abs/1809.03989)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
