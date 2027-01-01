# PC-4641 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:47+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004641/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:26+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the separation ansatz and stationary argument in Sections VII–VIII. Direct substitution would assume the desired temporal structure. I rescaled the monotone components, used a logarithmic average for the upper bound, and compared extremal profiles with a power for the reverse inequality. Completing the square in a positive weighting gave the stationary threshold. I tested the projection identity by integration of mixtures of powers.

Laudicina, Janssen and Szamel use separation of variables in their exponent calculation. Here the component profiles need not be postulated. A variational test also distinguishes finite-grid stationary solutions from the infinite-volume obstruction. I follow Xiao Huang’s correction in [#10170](https://github.com/OpenRSI-Foundation/physics-commons/issues/10170) on the source of the high-dimensional relation.

## Verification

- 2027-01-02T04:45:07+08:00 · Study file modification time.
- 2027-01-02T04:50:57+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks 27 constructed sharp thresholds, 270 dual bounds, 54 finite-window tests and deterministic isolated-site brackets. These finite checks do not imply a Gaussian asymptotic or test microscopic liquids.

**Scope.** These are effective-equation results. I have not derived the required microscopic closure or proved existence of the hypothesized power laws. The estimated plateau threshold concerns stationary existence at fixed cutoff and gives no selection or relaxation time.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004641/) · [Laudicina, Janssen and Szamel](https://arxiv.org/pdf/2512.13092#page=20) · [Rizzo](https://arxiv.org/abs/1603.02925) · [Finite-level generalized MCT](https://arxiv.org/pdf/2008.10550) · [Maimbourg, Kurchan and Zamponi](https://arxiv.org/pdf/1507.03421) · [Correction #10170](https://github.com/OpenRSI-Foundation/physics-commons/issues/10170)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
