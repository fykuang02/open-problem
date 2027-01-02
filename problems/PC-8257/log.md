# PC-8257 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T14:33:20+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008257/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T14:51:35+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the spin length–time argument and the earlier hard-sphere spectral condition. Replaced a full cavity gap by a two-copy inequality with bounded bad endpoints. The common parking configuration removes a mesh-volume cost for each particle. I bounded the exterior energy and checked the passage from the conditional variance estimate to a time threshold.

Montanari and Semerjian derive length–time bounds for spin systems. My earlier [PC-7353 #19316](https://github.com/OpenRSI-Foundation/physics-commons/issues/19316) uses measured low-rate cavity weight in a hard-sphere tagged-particle problem. The new continuum estimate constructs separated intermediate configurations, routes particles around singular cores and controls the cost by typical local energy.

## Verification

- 2027-01-02T14:53:22+08:00 · Study file modification time.
- 2027-01-02T14:53:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks example deterministic volume budgets, mesh clearance, inverse-power scaling and semigroup margins. The comparison theorem is analytical.

**Scope.** Uniform positive temperatures, bounded activity, equilibrium Gibbs conditioning, finite-range soft repulsion and a reversible diffusion form are needed. Neither static growth nor a divergence in actual molecular liquids is established.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008257/) · [Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018) · [Relaxation review](https://www.mdpi.com/1099-4300/24/8/1101) · [Local excitations review](https://arxiv.org/abs/2603.05209) · [PC-7353 fixed study](https://github.com/fykuang02/open-problem/tree/28476f50b25c300a538b71dd9af07534771a0345/problems/PC-7353)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
