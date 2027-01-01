# PC-3303 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T02:28:10+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003303/) with an all-state GitHub issue search. No earlier accepted solution appeared in the catalogue snapshot for this problem.
- 2027-01-02T02:39:10+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the card and earlier proposals, then read the fixed-potential kinetic and potential completions in GHNS v2. The ordinary soft-core limit does not justify the needed uniformity. I retained the source instead, used the support constraint before normal ordering and tracked where the bare interaction enters the proof of Proposition 2.10. I checked the number bootstrap, subtracted integral limit and power counting. A second pass checked the source norms, the replacement in (5.33) and the counting step. The dependence of all higher contractions has not been independently verified.

Giacomelli, Hainzl, Nam and Seiringer treat fixed L² potentials. I use their kinetic square estimates at the level of their proofs, with a smooth source localized inside the forbidden ball. The hard constraint gives an exact Q2+Q3 = −2Q4 expectation identity there, avoiding the potential square with its large bare norm. A case split supplies the counting bootstrap without assuming a sharp trial state.

## Verification

- 2027-01-02T02:42:06+08:00 · Study file modification time.
- 2027-01-02T02:42:07+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact rational checks cover the kinetic-square error exponents, the pre-normal-ordering support identity in a two-site model and the shell energy comparison. They do not certify the transfer of the analytic estimates.

**Scope.** This is a candidate lower bound only. Its main review point is the uniform transfer in Section 3 of the GHNS kinetic estimates. I have not independently rederived all their fermionic contraction bounds. There is no assertion of a matching hard-core upper bound.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003303/) · [Giacomelli, Hainzl, Nam and Seiringer, arXiv:2505.22340 v2](https://arxiv.org/pdf/2505.22340) · [Cluster-expansion upper estimate](https://arxiv.org/pdf/2301.08005) · [Related proposal #5704](https://github.com/OpenRSI-Foundation/physics-commons/issues/5704) · [Related proposal #7198](https://github.com/OpenRSI-Foundation/physics-commons/issues/7198)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
