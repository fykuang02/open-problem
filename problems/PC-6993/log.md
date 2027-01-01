# PC-6993 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:18+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006993/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the corrected comparison and the reference strategies. I used a spin cut to bound each transition and then controlled normalization in the two-state quotient. To test the exchange signs and nodal counts I reconstructed the small-volume density transfers and ran the analytic benchmark.

I follow Xiao Huang’s corrected striped benchmark in [#7654](https://github.com/OpenRSI-Foundation/physics-commons/issues/7654). The bound separates coherent gain from diagonal branch selection and gives a test before sampling cross matrix elements, including a near-optimum bound on order-parameter differences.

## Verification

- 2027-01-02T03:43:52+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy and rational arithmetic check both hoppings on 8, 16, 24 and 32 squares. An independent 4 by 4 expansion over 120 paired subsets tests the double occupancy, all nonzero spin and charge modes and the pair power.

**Scope.** The explicit test states have high energy. Neither arbitrary neural correlations nor general spin mixing preserve the rank hypotheses. Phase ordering and start-independent neural training at the required energy precision are open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006993/) · [Table S4](https://arxiv.org/pdf/2610.30321v3#page=29) · [Reference superposition](https://arxiv.org/abs/2611.16430) · [Auxiliary fields](https://arxiv.org/abs/2612.03996) · [Neural Gaussian trials](https://arxiv.org/abs/2611.26604)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
