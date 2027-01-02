# PC-91732 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:31:33+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17980) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:15+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the proposal and compared the exponent gap with Shmalo’s fixed source. Computed the two inverse hyperbolic cosines and checked positivity of the degree correction. Matched a tangent bound on weighted edge pairs to the growth of the finite layer Green function. Added the band test, counted connected tuples and bounded lost visits by pairs in the unpruned process.

Xiaotian Li’s [proposal #17980](https://github.com/OpenRSI-Foundation/physics-commons/issues/17980) fixes the margins in the question of Christoph, Morawski and Wigderson. Shmalo gives polynomial growth and a resolvent upper bound. The card reports exponents from 0.00744 to 0.23091. I keep the clique calibration but use expanding layers, collision estimates and a degree-dependent endpoint inequality to match the orders.

## Verification

- 2027-01-02T12:42:01+08:00 · Study file modification time.
- 2027-01-02T12:42:58+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Tests selected tangent and coercivity inequalities, integer degree rounding and the interval walk formula. These numerical checks supplement the proof.

**Scope.** Proposed full solution for the two stated margins and median, pending expert verification. No leading constant or uniform near-critical result is claimed.

## Sources

[Xiaotian Li, #17980](https://github.com/OpenRSI-Foundation/physics-commons/issues/17980) · [Christoph, Morawski and Wigderson](https://arxiv.org/abs/2608.19145) · [Shmalo, fixed source](https://raw.githubusercontent.com/yspennstate/near-regular-percolation-components/7e523f9bf492c2ad155d8b9f847a5b2f770c6dcf/paper/main.tex)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
